#include "Camera.h"
#include "Globals.h"
#include "Math3D.h"
#include "VirtualSphere.h"

Camera::Camera() {
	for (int i = 0; i < 16; i++) projection[i] = 0.0f;
	projection[0] = 1.0f;
	projection[5] = 1.0f;
	projection[10] = 1.0f;
	projection[15] = 1.0f;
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
