#include "Camera.h"
#include "Math3D.h"

#include <cmath>
#include <cstdio>

namespace {

bool Close(float actual, float expected, float tolerance = 1e-5f) {
	return std::fabs(actual - expected) <= tolerance;
}

constexpr int kKinds = 3;

/// A camera of each kind of projection, 2:1, looking down the view axis from
/// 10 away; the frustum and the orthographic one are off centre.
Camera TwoToOne(int kind) {
	Camera camera;
	if (kind == 0) camera.SetPerspective(40.0f, 2.0f, 1.0f, 100.0f);
	if (kind == 1) camera.SetFrustum(-0.5f, 1.5f, -0.25f, 0.75f, 1.0f, 100.0f);
	if (kind == 2) camera.SetOrthographic(-1.0f, 7.0f, -1.0f, 3.0f, 1.0f, 100.0f);
	Matrix4D rotation;
	InitRotationMatrix(rotation);
	camera.SetView(rotation, CPoint3D(0.0f, 0.0f, 0.0f), 10.0f);
	return camera;
}

bool SameProjection(const Camera & a, const Camera & b) {
	for (int i = 0; i < 16; i++) {
		if (a.GetProjectionMatrix()[i] != b.GetProjectionMatrix()[i]) return false;
	}
	return true;
}

/// Widens a camera to `aspect` and looks, in a viewport of that shape, for
/// what the camera showed before. 0 if all is as it should be.
int CheckWidened(int kind, int width, int height) {
	const Camera before = TwoToOne(kind);
	Camera after = before;
	const float aspect = static_cast<float>(width) / height;
	after.WidenToAspect(aspect);
	const Viewport old{0, 0, 800, 400};
	const Viewport wide{0, 0, width, height};

	// The old view's corners, edges and middle, at a depth inside it.
	for (float u : {0.0f, 0.5f, 1.0f}) {
		for (float v : {0.0f, 0.5f, 1.0f}) {
			Ray ray;
			if (!before.RayThroughPixel(old, u * old.width, v * old.height, ray)) return 1;
			const CPoint3D point = ray.origin + ray.direction * 8.0f;
			float x, y, depth;
			if (!after.ProjectToWindow(wide, point, x, y, depth)) return 2;
			if (x < -0.01f || x > width + 0.01f || y < -0.01f || y > height + 0.01f) return 3;
			// The old view fills one direction of the new one and is centred
			// in the other.
			const float scale = std::fmin(width / 800.0f, height / 400.0f);
			const float expectedX = (width - 800.0f * scale) / 2 + u * 800.0f * scale;
			const float expectedY = (height - 400.0f * scale) / 2 + v * 400.0f * scale;
			if (!Close(x, expectedX, 0.01f) || !Close(y, expectedY, 0.01f)) return 4;
		}
	}

	// Equal lengths across and up the view take equal numbers of pixels.
	float x0, y0, x1, y1, x2, y2, depth;
	if (!after.ProjectToWindow(wide, CPoint3D(0.0f, 0.0f, 0.0f), x0, y0, depth) ||
		!after.ProjectToWindow(wide, CPoint3D(1.0f, 0.0f, 0.0f), x1, y1, depth) ||
		!after.ProjectToWindow(wide, CPoint3D(0.0f, 1.0f, 0.0f), x2, y2, depth))
		return 5;
	if (!Close(x1 - x0, y0 - y2, 0.01f)) return 6;
	return 0;
}

int CheckWidenToAspect() {
	for (int kind = 0; kind < kKinds; kind++) {
		// Much wider and much taller than 2:1, and a little of each.
		const int sizes[][2] = {{3000, 500}, {900, 400}, {400, 1500}, {700, 400}, {800, 400}};
		for (const auto & size : sizes) {
			const int failed = CheckWidened(kind, size[0], size[1]);
			if (failed) {
				std::fprintf(stderr, "widening kind %d to %d x %d: check %d\n", kind, size[0],
							 size[1], failed);
				return 1;
			}
		}
		const Camera before = TwoToOne(kind);
		for (float aspect : {2.0f, 0.0f, -1.0f, INFINITY, NAN}) {
			Camera camera = before;
			camera.WidenToAspect(aspect);
			if (!SameProjection(camera, before)) {
				std::fprintf(stderr, "widening kind %d to %f changed it\n", kind, aspect);
				return 1;
			}
		}
	}
	return 0;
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

	if (CheckWidenToAspect()) return 5;

	std::printf("camera tests passed\n");
	return 0;
}
