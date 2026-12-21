#include "Geometries.h"

#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

namespace {

// Matrix2D::SVD(out = U, gain = diag(W), in = V) as used by the canvas: the input is a
// symmetric positive semi-definite covariance matrix. Checks A = U W U^T, U^T U = I,
// W >= 0 and W sorted in descending order. (V is not compared: SVD sorts W and U but
// does not apply the same permutation to V, which the one caller does not use.)
bool Check(const char *name, const Matrix2D &A, float tolerance) {
	Matrix2D U, W, V;
	A.SVD(&U, &W, &V);
	const int n = A.ncols;
	double reconstruct = 0.0, ortho = 0.0, wmax = 0.0;
	bool ok = true;
	for (int j = 0; j < n; j++) {
		const float w = W.data[j * n + j];
		if (!(w >= 0.0f)) {
			std::fprintf(stderr, "%s: negative or NaN singular value %g\n", name, w);
			ok = false;
		}
		if (j > 0 && w > W.data[(j - 1) * n + j - 1]) {
			std::fprintf(stderr, "%s: singular values not sorted\n", name);
			ok = false;
		}
		if (w > wmax) wmax = w;
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			double s = 0.0;
			for (int k = 0; k < n; k++) {
				s += double(U.data[i * n + k]) * W.data[k * n + k] * U.data[j * n + k];
			}
			reconstruct = std::fmax(reconstruct, std::fabs(s - A.data[i * n + j]));
		}
	}
	for (int a = 0; a < n; a++) {
		for (int b = 0; b < n; b++) {
			double su = 0.0;
			for (int i = 0; i < n; i++) su += double(U.data[i * n + a]) * U.data[i * n + b];
			const bool zeroCol = W.data[a * n + a] == 0.0f || W.data[b * n + b] == 0.0f;
			if (!zeroCol) ortho = std::fmax(ortho, std::fabs(su - (a == b ? 1.0 : 0.0)));
		}
	}
	std::printf("%s: |A-UWUt|max=%.3g  |UtU-I|=%.3g  wmax=%.3g\n", name, reconstruct, ortho, wmax);
	const double scale = wmax > 1.0 ? wmax : 1.0;
	if (!(reconstruct <= tolerance * scale)) { std::fprintf(stderr, "%s: reconstruction error too large\n", name); ok = false; }
	if (!(ortho <= tolerance)) { std::fprintf(stderr, "%s: U not orthonormal\n", name); ok = false; }
	return ok;
}

Matrix2D Make(int m, int n, const std::vector<float> &v) {
	return Matrix2D(m, n, v.data());
}

} // namespace

int main() {
	bool ok = true;
	std::mt19937 rng(12345);
	std::uniform_real_distribution<float> dist(-1.0f, 1.0f);
	// Covariance of random point sets, built the way mpGLCanvas does: (B^T B) / N.
	auto covariance = [&](int points, float flatten) {
		std::vector<float> b(points * 3);
		for (int i = 0; i < points; i++) {
			b[i * 3 + 0] = dist(rng) * 3.0f;
			b[i * 3 + 1] = dist(rng);
			b[i * 3 + 2] = dist(rng) * flatten;
		}
		Matrix2D locs = Make(points, 3, b);
		Matrix2D cov = locs.Transpose() * locs;
		cov *= 1.0f / points;
		return cov;
	};
	for (int i = 0; i < 50; i++) {
		char name[32];
		std::snprintf(name, sizeof name, "covariance-%d", i);
		ok &= Check(name, covariance(4 + i % 9, i % 2 ? 1.0f : 0.001f), 1e-4f);
	}
	// A coplanar set gives an exactly rank-2 covariance.
	ok &= Check("coplanar", covariance(6, 0.0f), 1e-4f);
	// Rank deficient symmetric matrix.
	ok &= Check("rank1", Make(3, 3, {1, 2, 3, 2, 4, 6, 3, 6, 9}), 1e-4f);
	// Widely different singular values (like a planar covariance matrix).
	ok &= Check("graded", Make(3, 3, {1000, 0.3f, 0.1f, 0.3f, 1, 0.01f, 0.1f, 0.01f, 0.001f}), 1e-4f);
	// Symmetric positive semi-definite covariance of a nearly planar point set.
	ok &= Check("covariance", Make(3, 3, {2.5f, 0.7f, 1e-4f, 0.7f, 1.1f, 2e-4f, 1e-4f, 2e-4f, 1e-6f}), 1e-4f);
	return ok ? 0 : 1;
}
