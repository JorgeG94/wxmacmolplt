#include "Camera.h"
#include "Globals.h"
#include "Math3D.h"
#include "VirtualSphere.h"

#include <cmath>

Camera::Camera() {
	for (int i = 0; i < 16; i++) projection[i] = 0.0f;
	projection[0] = 1.0f;
	projection[5] = 1.0f;
	projection[10] = 1.0f;
	projection[15] = 1.0f;
	for (int i = 0; i < 16; i++) modelView[i] = 0.0f;
	modelView[0] = 1.0f;
	modelView[5] = 1.0f;
	modelView[10] = 1.0f;
	modelView[15] = 1.0f;
	for (int column = 0; column < 4; column++) {
		for (int row = 0; row < 4; row++) viewRotation[column][row] = (column == row) ? 1.0f : 0.0f;
	}
	viewCentroid = CPoint3D(0.0f, 0.0f, 0.0f);
	viewWindowSize = 0.0f;
}

void Camera::SetPerspective(float fovDegrees, float aspectRatio,
							float nearPlane, float farPlane) {
	for (int i = 0; i < 16; i++) projection[i] = 0.0f;
	const float radians = fovDegrees * kPi / 180.0f;
	const float top = nearPlane * tan(radians * 0.5f);
	const float right = top * aspectRatio;
	const float width = right - (-right);
	const float height = top - (-top);

	projection[0] = 2.0f * nearPlane / width;
	projection[5] = 2.0f * nearPlane / height;
	projection[8] = 0.0f;
	projection[9] = 0.0f;
	projection[10] = -(farPlane + nearPlane) / (farPlane - nearPlane);
	projection[11] = -1.0f;
	projection[14] = -(2.0f * farPlane * nearPlane) / (farPlane - nearPlane);
	projection[15] = 0.0f;
}

void Camera::SetFrustum(float left, float right, float bottom, float top,
						float nearPlane, float farPlane) {
	for (int i = 0; i < 16; i++) projection[i] = 0.0f;
	projection[0] = 2.0f * nearPlane / (right - left);
	projection[5] = 2.0f * nearPlane / (top - bottom);
	projection[8] = (right + left) / (right - left);
	projection[9] = (top + bottom) / (top - bottom);
	projection[10] = -(farPlane + nearPlane) / (farPlane - nearPlane);
	projection[11] = -1.0f;
	projection[14] = -(2.0f * farPlane * nearPlane) / (farPlane - nearPlane);
	projection[15] = 0.0f;
}

void Camera::SetOrthographic(float left, float right, float bottom, float top,
							 float nearPlane, float farPlane) {
	for (int i = 0; i < 16; i++) projection[i] = 0.0f;
	projection[0] = 2.0f / (right - left);
	projection[5] = 2.0f / (top - bottom);
	projection[10] = -2.0f / (farPlane - nearPlane);
	projection[12] = -(right + left) / (right - left);
	projection[13] = -(top + bottom) / (top - bottom);
	projection[14] = -(farPlane + nearPlane) / (farPlane - nearPlane);
	projection[15] = 1.0f;
}

void Camera::SetViewSize(float aspectRatio, float windowSize, float fovDegrees) {
	const float nearPlane = 0.1f;
	const float farPlane = 1000.0f;
	const float halfWidth = nearPlane * tan(fovDegrees * kPi / 180.0f);
	if (halfWidth > 0.001f) {
		const float top = (aspectRatio > 1.0f) ? halfWidth / aspectRatio : halfWidth;
		const float right = (aspectRatio > 1.0f) ? halfWidth : top * aspectRatio;
		SetFrustum(-right, right, -top, top, nearPlane, farPlane);
	} else {
		float right = windowSize;
		float top = windowSize;
		if (aspectRatio > 1.0f) top = right / aspectRatio;
		else right = top * aspectRatio;
		SetOrthographic(-right, right, -top, top, nearPlane, farPlane);
	}
}

void Camera::WidenToAspect(float aspectRatio) {
	if (!(aspectRatio > 0.0f) || !std::isfinite(aspectRatio)) return;
	// The diagonal holds the scale from view to clip coordinates, so for every
	// kind of projection here the aspect ratio is their quotient.
	const float current = std::fabs(projection[5] / projection[0]);
	if (!(current > 0.0f) || !std::isfinite(current)) return;
	const float widening = aspectRatio / current;
	// Rounding alone must not move anything.
	if (std::fabs(widening - 1.0f) < 1e-6f) return;
	// Shrinking a row of the (column major) matrix about the centre of the
	// window: x to widen, y to heighten.
	const int row = widening > 1.0f ? 0 : 1;
	const float factor = widening > 1.0f ? 1.0f / widening : widening;
	for (int column = 0; column < 4; column++) projection[column * 4 + row] *= factor;
}

float Camera::ZoomFromWheel(float currentWindowSize, int wheelRotation, int wheelDelta) {
	if (wheelDelta == 0) return currentWindowSize;
	return currentWindowSize *
		   ((wheelRotation * 0.01f) / wheelDelta + 1.0f);
}

float Camera::ZoomByFactor(float currentWindowSize, float factor) {
	return currentWindowSize * factor;
}

void Camera::TrackballRotate(const ScreenPoint & from,
							 const ScreenPoint & to,
							 const ScreenPoint & center,
							 long radius,
							 Matrix4D modelRotation,
							 Matrix4D result) {
	VirtualSphereQD3D(from, to, center, radius, result, modelRotation);
	OrthogonalizeRotationMatrix(result);
}

void Camera::SetView(const Matrix4D rotation, const CPoint3D & centroid, float windowSize) {
	for (int column = 0; column < 4; column++) {
		for (int row = 0; row < 4; row++) viewRotation[column][row] = rotation[column][row];
	}
	viewCentroid = centroid;
	viewWindowSize = windowSize;
	// OpenGL multiplies translate(0, 0, -windowSize) * rotation *
	// translate(-centroid), with the rotation's memory read as column major
	// (Matrix4D[i][j] is column i, row j).
	for (int column = 0; column < 3; column++) {
		for (int row = 0; row < 3; row++) modelView[column * 4 + row] = rotation[column][row];
		modelView[column * 4 + 3] = 0.0f;
	}
	const float shifted[3] = {-centroid.x, -centroid.y, -centroid.z};
	for (int row = 0; row < 3; row++) {
		float value = rotation[3][row];
		for (int column = 0; column < 3; column++) value += rotation[column][row] * shifted[column];
		modelView[12 + row] = value;
	}
	modelView[14] -= windowSize;
	modelView[15] = 1.0f;
}

namespace {

/// out = a * b for 4 x 4 column major matrices.
void Multiply(const double * a, const double * b, double * out) {
	for (int column = 0; column < 4; column++) {
		for (int row = 0; row < 4; row++) {
			double sum = 0.0;
			for (int k = 0; k < 4; k++) sum += a[k * 4 + row] * b[column * 4 + k];
			out[column * 4 + row] = sum;
		}
	}
}

/// Inverse of a 4 x 4 matrix by cofactors; false when it is singular.
bool Invert(const double * m, double * inv) {
	inv[0] = m[5] * m[10] * m[15] - m[5] * m[11] * m[14] - m[9] * m[6] * m[15] +
			 m[9] * m[7] * m[14] + m[13] * m[6] * m[11] - m[13] * m[7] * m[10];
	inv[4] = -m[4] * m[10] * m[15] + m[4] * m[11] * m[14] + m[8] * m[6] * m[15] -
			 m[8] * m[7] * m[14] - m[12] * m[6] * m[11] + m[12] * m[7] * m[10];
	inv[8] = m[4] * m[9] * m[15] - m[4] * m[11] * m[13] - m[8] * m[5] * m[15] +
			 m[8] * m[7] * m[13] + m[12] * m[5] * m[11] - m[12] * m[7] * m[9];
	inv[12] = -m[4] * m[9] * m[14] + m[4] * m[10] * m[13] + m[8] * m[5] * m[14] -
			  m[8] * m[6] * m[13] - m[12] * m[5] * m[10] + m[12] * m[6] * m[9];
	inv[1] = -m[1] * m[10] * m[15] + m[1] * m[11] * m[14] + m[9] * m[2] * m[15] -
			 m[9] * m[3] * m[14] - m[13] * m[2] * m[11] + m[13] * m[3] * m[10];
	inv[5] = m[0] * m[10] * m[15] - m[0] * m[11] * m[14] - m[8] * m[2] * m[15] +
			 m[8] * m[3] * m[14] + m[12] * m[2] * m[11] - m[12] * m[3] * m[10];
	inv[9] = -m[0] * m[9] * m[15] + m[0] * m[11] * m[13] + m[8] * m[1] * m[15] -
			 m[8] * m[3] * m[13] - m[12] * m[1] * m[11] + m[12] * m[3] * m[9];
	inv[13] = m[0] * m[9] * m[14] - m[0] * m[10] * m[13] - m[8] * m[1] * m[14] +
			  m[8] * m[2] * m[13] + m[12] * m[1] * m[10] - m[12] * m[2] * m[9];
	inv[2] = m[1] * m[6] * m[15] - m[1] * m[7] * m[14] - m[5] * m[2] * m[15] +
			 m[5] * m[3] * m[14] + m[13] * m[2] * m[7] - m[13] * m[3] * m[6];
	inv[6] = -m[0] * m[6] * m[15] + m[0] * m[7] * m[14] + m[4] * m[2] * m[15] -
			 m[4] * m[3] * m[14] - m[12] * m[2] * m[7] + m[12] * m[3] * m[6];
	inv[10] = m[0] * m[5] * m[15] - m[0] * m[7] * m[13] - m[4] * m[1] * m[15] +
			  m[4] * m[3] * m[13] + m[12] * m[1] * m[7] - m[12] * m[3] * m[5];
	inv[14] = -m[0] * m[5] * m[14] + m[0] * m[6] * m[13] + m[4] * m[1] * m[14] -
			  m[4] * m[2] * m[13] - m[12] * m[1] * m[6] + m[12] * m[2] * m[5];
	inv[3] = -m[1] * m[6] * m[11] + m[1] * m[7] * m[10] + m[5] * m[2] * m[11] -
			 m[5] * m[3] * m[10] - m[9] * m[2] * m[7] + m[9] * m[3] * m[6];
	inv[7] = m[0] * m[6] * m[11] - m[0] * m[7] * m[10] - m[4] * m[2] * m[11] +
			 m[4] * m[3] * m[10] + m[8] * m[2] * m[7] - m[8] * m[3] * m[6];
	inv[11] = -m[0] * m[5] * m[11] + m[0] * m[7] * m[9] + m[4] * m[1] * m[11] -
			  m[4] * m[3] * m[9] - m[8] * m[1] * m[7] + m[8] * m[3] * m[5];
	inv[15] = m[0] * m[5] * m[10] - m[0] * m[6] * m[9] - m[4] * m[1] * m[10] +
			  m[4] * m[2] * m[9] + m[8] * m[1] * m[6] - m[8] * m[2] * m[5];
	const double det = m[0] * inv[0] + m[1] * inv[4] + m[2] * inv[8] + m[3] * inv[12];
	if (det == 0.0 || !std::isfinite(det)) return false;
	for (int i = 0; i < 16; i++) inv[i] /= det;
	return true;
}

/// projection * modelView in double precision.
void ModelViewProjection(const float * projection, const float * modelView, double * out) {
	double p[16];
	double mv[16];
	for (int i = 0; i < 16; i++) {
		p[i] = projection[i];
		mv[i] = modelView[i];
	}
	Multiply(p, mv, out);
}

} // namespace

bool Camera::ProjectToWindow(const Viewport & viewport, const CPoint3D & point,
							 float & x, float & y, float & depth) const {
	if (viewport.width <= 0 || viewport.height <= 0) return false;
	double mvp[16];
	ModelViewProjection(projection, modelView, mvp);
	const double in[4] = {point.x, point.y, point.z, 1.0};
	double clip[4];
	for (int row = 0; row < 4; row++) {
		clip[row] = 0.0;
		for (int k = 0; k < 4; k++) clip[row] += mvp[k * 4 + row] * in[k];
	}
	double eyeZ = modelView[2] * in[0] + modelView[6] * in[1] + modelView[10] * in[2] +
				  modelView[14];
	if (clip[3] <= 0.0 || eyeZ >= 0.0) return false;
	x = static_cast<float>((clip[0] / clip[3] * 0.5 + 0.5) * viewport.width);
	y = static_cast<float>((0.5 - clip[1] / clip[3] * 0.5) * viewport.height);
	depth = static_cast<float>(-eyeZ);
	return true;
}

bool Camera::RayThroughPixel(const Viewport & viewport, float x, float y, Ray & ray) const {
	if (viewport.width <= 0 || viewport.height <= 0) return false;
	double mvp[16];
	double inverse[16];
	ModelViewProjection(projection, modelView, mvp);
	if (!Invert(mvp, inverse)) return false;
	const double ndcX = 2.0 * x / viewport.width - 1.0;
	const double ndcY = 1.0 - 2.0 * y / viewport.height;
	double points[2][3];
	for (int i = 0; i < 2; i++) {
		const double ndc[4] = {ndcX, ndcY, i == 0 ? -1.0 : 1.0, 1.0};
		double out[4];
		for (int row = 0; row < 4; row++) {
			out[row] = 0.0;
			for (int k = 0; k < 4; k++) out[row] += inverse[k * 4 + row] * ndc[k];
		}
		if (out[3] == 0.0) return false;
		for (int axis = 0; axis < 3; axis++) points[i][axis] = out[axis] / out[3];
	}
	double d[3];
	double length = 0.0;
	for (int axis = 0; axis < 3; axis++) {
		d[axis] = points[1][axis] - points[0][axis];
		length += d[axis] * d[axis];
	}
	length = std::sqrt(length);
	if (!(length > 0.0) || !std::isfinite(length)) return false;
	ray.origin = CPoint3D(static_cast<float>(points[0][0]), static_cast<float>(points[0][1]),
						  static_cast<float>(points[0][2]));
	ray.direction = CPoint3D(static_cast<float>(d[0] / length), static_cast<float>(d[1] / length),
							 static_cast<float>(d[2] / length));
	return true;
}
