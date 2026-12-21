#include "WindowProjection.h"

#include <cmath>
#include <utility>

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

/// Inverse of a 4 x 4 column major matrix by Gauss-Jordan elimination with
/// partial pivoting; false when it is singular.
bool Invert(const double * m, double * out) {
	double a[4][8];
	for (int row = 0; row < 4; row++) {
		for (int column = 0; column < 4; column++) {
			a[row][column] = m[column * 4 + row];
			a[row][4 + column] = (row == column) ? 1.0 : 0.0;
		}
	}
	for (int column = 0; column < 4; column++) {
		int pivot = column;
		for (int row = column + 1; row < 4; row++) {
			if (std::fabs(a[row][column]) > std::fabs(a[pivot][column])) pivot = row;
		}
		if (std::fabs(a[pivot][column]) < 1e-300) return false;
		if (pivot != column) {
			for (int k = 0; k < 8; k++) std::swap(a[pivot][k], a[column][k]);
		}
		const double scale = 1.0 / a[column][column];
		for (int k = 0; k < 8; k++) a[column][k] *= scale;
		for (int row = 0; row < 4; row++) {
			if (row == column) continue;
			const double factor = a[row][column];
			if (factor == 0.0) continue;
			for (int k = 0; k < 8; k++) a[row][k] -= factor * a[column][k];
		}
	}
	for (int row = 0; row < 4; row++) {
		for (int column = 0; column < 4; column++) out[column * 4 + row] = a[row][4 + column];
	}
	return true;
}

} // namespace

WindowProjection::WindowProjection(const Camera & camera, int viewportWidth,
								   int viewportHeight)
	: invertible(false), width(viewportWidth), height(viewportHeight) {
	for (int i = 0; i < 16; i++) {
		modelView[i] = camera.GetModelViewMatrix()[i];
		projection[i] = camera.GetProjectionMatrix()[i];
	}
	double combined[16];
	Multiply(projection, modelView, combined);
	invertible = Invert(combined, inverse);
}

bool WindowProjection::Project(double x, double y, double z, double window[3]) const {
	const double in[4] = {x, y, z, 1.0};
	double eye[4];
	double clip[4];
	for (int row = 0; row < 4; row++) {
		eye[row] = 0.0;
		for (int k = 0; k < 4; k++) eye[row] += modelView[k * 4 + row] * in[k];
	}
	for (int row = 0; row < 4; row++) {
		clip[row] = 0.0;
		for (int k = 0; k < 4; k++) clip[row] += projection[k * 4 + row] * eye[k];
	}
	if (clip[3] == 0.0) return false;
	for (int i = 0; i < 3; i++) clip[i] = (clip[i] / clip[3]) * 0.5 + 0.5;
	window[0] = clip[0] * width;
	window[1] = clip[1] * height;
	window[2] = clip[2];
	return true;
}

bool WindowProjection::Unproject(double windowX, double windowY, double windowZ,
								 double model[3]) const {
	if (!invertible || width < 1 || height < 1) return false;
	double in[4] = {
		(windowX / width) * 2.0 - 1.0,
		(windowY / height) * 2.0 - 1.0,
		windowZ * 2.0 - 1.0,
		1.0};
	double out[4];
	for (int row = 0; row < 4; row++) {
		out[row] = 0.0;
		for (int k = 0; k < 4; k++) out[row] += inverse[k * 4 + row] * in[k];
	}
	if (out[3] == 0.0) return false;
	for (int i = 0; i < 3; i++) model[i] = out[i] / out[3];
	return true;
}

void WindowProjection::EyeAxis(int row, double axis[3]) const {
	for (int column = 0; column < 3; column++) axis[column] = modelView[column * 4 + row];
}
