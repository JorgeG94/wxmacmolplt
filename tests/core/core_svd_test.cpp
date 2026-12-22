#include "Geometries.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <random>
#include <vector>

namespace {

// Matrix2D::SVD(U, W, V) decomposes an m x n matrix A of any shape into
// U (m x k), W (k x k, diagonal) and V (n x k), k = min(m, n), so that
// A = U W V^T. Checks, per matrix: A = U W V^T, U and V orthonormal on the
// columns of nonzero singular values, W >= 0 and sorted in descending order, and
// W equal to the singular values computed independently in double (square roots
// of the eigenvalues of A^T A, by Jacobi rotations).

// Eigenvalues of the symmetric n x n matrix s (row-major, destroyed), by cyclic
// Jacobi rotations in double.
std::vector<double> JacobiEigenvalues(std::vector<double> s, int n) {
	for (int sweep = 0; sweep < 100; sweep++) {
		double off = 0.0;
		for (int p = 0; p < n; p++)
			for (int q = p + 1; q < n; q++) off += s[p * n + q] * s[p * n + q];
		if (off < 1e-300) break;
		for (int p = 0; p < n; p++) {
			for (int q = p + 1; q < n; q++) {
				if (s[p * n + q] == 0.0) continue;
				const double theta = (s[q * n + q] - s[p * n + p]) / (2.0 * s[p * n + q]);
				const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
				const double c = 1.0 / std::sqrt(t * t + 1.0), sn = t * c;
				for (int k = 0; k < n; k++) {
					const double kp = s[k * n + p], kq = s[k * n + q];
					s[k * n + p] = c * kp - sn * kq;
					s[k * n + q] = sn * kp + c * kq;
				}
				for (int k = 0; k < n; k++) {
					const double pk = s[p * n + k], qk = s[q * n + k];
					s[p * n + k] = c * pk - sn * qk;
					s[q * n + k] = sn * pk + c * qk;
				}
			}
		}
	}
	std::vector<double> e(n);
	for (int i = 0; i < n; i++) e[i] = s[i * n + i];
	return e;
}

// Singular values of A in descending order, from the eigenvalues of A^T A (or
// A A^T when A is wide), in double.
std::vector<double> ReferenceSingularValues(const Matrix2D &A) {
	const bool tall = A.nrows >= A.ncols;
	const int k = tall ? A.ncols : A.nrows;
	std::vector<double> g(k * k, 0.0);
	for (int i = 0; i < k; i++) {
		for (int j = 0; j < k; j++) {
			double s = 0.0;
			const int len = tall ? A.nrows : A.ncols;
			for (int r = 0; r < len; r++) {
				s += tall ? double(A.data[r * A.ncols + i]) * A.data[r * A.ncols + j]
				          : double(A.data[i * A.ncols + r]) * A.data[j * A.ncols + r];
			}
			g[i * k + j] = s;
		}
	}
	std::vector<double> e = JacobiEigenvalues(g, k);
	for (double &x : e) x = std::sqrt(std::fmax(x, 0.0));
	std::sort(e.begin(), e.end(), std::greater<double>());
	return e;
}

bool Decompose(const Matrix2D &A, Matrix2D &U, Matrix2D &W, Matrix2D &V) {
	return A.SVD(&U, &W, &V);
}

// Prints the worst error of each kind over all matrices checked (SVD_VERBOSE=1 prints every matrix).
struct Worst { double reconstruct = 0, ortho = 0, w = 0; } worst;

// symmetric: A is symmetric positive semi-definite, so also A = U W U^T.
bool Check(const char *name, const Matrix2D &A, bool symmetric = false) {
	Matrix2D U, W, V;
	if (!Decompose(A, U, W, V)) {
		std::fprintf(stderr, "%s: SVD reported failure\n", name);
		return false;
	}
	const int m = A.nrows, n = A.ncols, k = std::min(m, n);
	bool ok = true;
	if (U.nrows != m || U.ncols != k || V.nrows != n || V.ncols != k || W.nrows != k || W.ncols != k) {
		std::fprintf(stderr, "%s: wrong output shape U %dx%d W %dx%d V %dx%d\n", name, U.nrows,
		             U.ncols, W.nrows, W.ncols, V.nrows, V.ncols);
		return false;
	}
	std::vector<double> w(k);
	double wmax = 0.0;
	for (int j = 0; j < k; j++) {
		w[j] = W.data[j * W.ncols + j];
		if (!(w[j] >= 0.0)) {
			std::fprintf(stderr, "%s: negative or NaN singular value %g\n", name, w[j]);
			ok = false;
		}
		if (j > 0 && w[j] > w[j - 1]) {
			std::fprintf(stderr, "%s: singular values not sorted\n", name);
			ok = false;
		}
		wmax = std::fmax(wmax, w[j]);
	}
	// A is small enough for everything to be judged against its largest singular value.
	const double tol = 1e-4 * std::fmax(wmax, 1e-30);
	double reconstruct = 0.0, reconstructSym = 0.0;
	for (int i = 0; i < m; i++) {
		for (int j = 0; j < n; j++) {
			double s = 0.0, ss = 0.0;
			for (int q = 0; q < k; q++) {
				s += double(U.data[i * k + q]) * w[q] * V.data[j * k + q];
				if (symmetric) ss += double(U.data[i * k + q]) * w[q] * U.data[j * k + q];
			}
			reconstruct = std::fmax(reconstruct, std::fabs(s - A.data[i * n + j]));
			if (symmetric) reconstructSym = std::fmax(reconstructSym, std::fabs(ss - A.data[i * n + j]));
		}
	}
	// Columns belonging to a (numerically) zero singular value are not constrained.
	double orthoU = 0.0, orthoV = 0.0;
	for (int a = 0; a < k; a++) {
		for (int b = 0; b < k; b++) {
			if (w[a] <= 1e-5 * wmax || w[b] <= 1e-5 * wmax) continue;
			double su = 0.0, sv = 0.0;
			for (int i = 0; i < m; i++) su += double(U.data[i * k + a]) * U.data[i * k + b];
			for (int i = 0; i < n; i++) sv += double(V.data[i * k + a]) * V.data[i * k + b];
			orthoU = std::fmax(orthoU, std::fabs(su - (a == b ? 1.0 : 0.0)));
			orthoV = std::fmax(orthoV, std::fabs(sv - (a == b ? 1.0 : 0.0)));
		}
	}
	const std::vector<double> ref = ReferenceSingularValues(A);
	double wError = 0.0;
	for (int j = 0; j < k; j++) wError = std::fmax(wError, std::fabs(w[j] - ref[j]));
	if (std::getenv("SVD_VERBOSE")) std::printf("%s (%dx%d): |A-UWVt|=%.3g |A-UWUt|=%.3g |UtU-I|=%.3g |VtV-I|=%.3g |W-ref|=%.3g wmax=%.3g\n",
	            name, m, n, reconstruct, reconstructSym, orthoU, orthoV, wError, wmax);
	worst.reconstruct = std::fmax(worst.reconstruct, reconstruct / std::fmax(wmax, 1e-30));
	worst.ortho = std::fmax(worst.ortho, std::fmax(orthoU, orthoV));
	worst.w = std::fmax(worst.w, wError / std::fmax(wmax, 1e-30));
	if (!(reconstruct <= tol)) { std::fprintf(stderr, "%s: reconstruction error too large\n", name); ok = false; }
	if (!(reconstructSym <= tol)) { std::fprintf(stderr, "%s: A != U W U^T\n", name); ok = false; }
	if (!(orthoU <= 1e-4)) { std::fprintf(stderr, "%s: U not orthonormal\n", name); ok = false; }
	if (!(orthoV <= 1e-4)) { std::fprintf(stderr, "%s: V not orthonormal\n", name); ok = false; }
	if (!(wError <= tol)) { std::fprintf(stderr, "%s: singular values differ from the reference\n", name); ok = false; }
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

	auto random = [&](int m, int n) {
		std::vector<float> v(m * n);
		for (float &x : v) x = dist(rng);
		return Make(m, n, v);
	};
	// Random orthogonal q x q matrix (Gram-Schmidt in double), row-major.
	auto orthogonal = [&](int q) {
		std::vector<double> o(q * q);
		for (int c = 0; c < q; c++) {
			for (;;) {
				std::vector<double> col(q);
				for (double &x : col) x = dist(rng);
				for (int p = 0; p < c; p++) {
					double d = 0.0;
					for (int r = 0; r < q; r++) d += col[r] * o[r * q + p];
					for (int r = 0; r < q; r++) col[r] -= d * o[r * q + p];
				}
				double len = 0.0;
				for (double x : col) len += x * x;
				len = std::sqrt(len);
				if (len < 1e-3) continue;
				for (int r = 0; r < q; r++) o[r * q + c] = col[r] / len;
				break;
			}
		}
		return o;
	};
	// m x n matrix with the given singular values: Q1 diag(s) Q2^T.
	auto withSingularValues = [&](int m, int n, const std::vector<double> &s) {
		const int k = std::min(m, n);
		const std::vector<double> q1 = orthogonal(m), q2 = orthogonal(n);
		std::vector<float> v(m * n);
		for (int i = 0; i < m; i++) {
			for (int j = 0; j < n; j++) {
				double x = 0.0;
				for (int q = 0; q < k; q++) x += q1[i * m + q] * s[q] * q2[j * n + q];
				v[i * n + j] = float(x);
			}
		}
		return Make(m, n, v);
	};

	// Random matrices of every shape: square, tall, wide.
	const int shapes[][2] = {{3, 3}, {5, 5}, {4, 3}, {6, 2}, {3, 4}, {2, 6}, {1, 3}, {3, 1}, {1, 1}, {8, 8}, {10, 4}, {4, 10}};
	for (const auto &sh : shapes) {
		for (int i = 0; i < 20; i++) {
			char name[48];
			std::snprintf(name, sizeof name, "random-%dx%d-%d", sh[0], sh[1], i);
			ok &= Check(name, random(sh[0], sh[1]));
		}
	}

	// Rank deficient: products of thin random factors.
	{
		const int ranks[][3] = {{3, 3, 1}, {3, 3, 2}, {5, 5, 2}, {4, 3, 1}, {4, 3, 2}, {6, 2, 1}, {3, 4, 2}, {2, 6, 1}};
		for (const auto &r : ranks) {
			char name[48];
			std::snprintf(name, sizeof name, "rank%d", r[2]);
			Matrix2D x = random(r[0], r[2]), y = random(r[2], r[1]);
			ok &= Check(name, x * y);
		}
	}

	// Graded singular values, 1e3 down to 1e-3.
	ok &= Check("graded-3x3", withSingularValues(3, 3, {1e3, 1.0, 1e-3}));
	ok &= Check("graded-5x5", withSingularValues(5, 5, {1e3, 10.0, 1.0, 1e-2, 1e-3}));
	ok &= Check("graded-4x3", withSingularValues(4, 3, {1e3, 1.0, 1e-3}));
	ok &= Check("graded-3x4", withSingularValues(3, 4, {1e3, 1.0, 1e-3}));
	ok &= Check("graded-6x2", withSingularValues(6, 2, {1e3, 1e-3}));

	// Repeated singular values.
	ok &= Check("identity", Make(3, 3, {1, 0, 0, 0, 1, 0, 0, 0, 1}));
	ok &= Check("repeated-4x3", withSingularValues(4, 3, {2.0, 2.0, 0.5}));

	// The zero matrix: all singular values are zero.
	for (const auto &sh : {std::pair<int, int>{3, 3}, {4, 3}, {3, 4}}) {
		Matrix2D z(sh.first, sh.second);
		z = 0.0f;
		Matrix2D U, W, V;
		bool good = Decompose(z, U, W, V);
		for (int j = 0; j < std::min(sh.first, sh.second); j++) good &= W.data[j * W.ncols + j] == 0.0f;
		if (std::getenv("SVD_VERBOSE")) std::printf("zero (%dx%d): %s\n", sh.first, sh.second, good ? "ok" : "FAILED");
		ok &= good;
	}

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
		ok &= Check(name, covariance(4 + i % 9, i % 2 ? 1.0f : 0.001f), true);
	}
	// A coplanar set gives an exactly rank-2 covariance.
	ok &= Check("coplanar", covariance(6, 0.0f), true);
	// Rank deficient symmetric matrix.
	ok &= Check("rank1-symmetric", Make(3, 3, {1, 2, 3, 2, 4, 6, 3, 6, 9}), true);
	// Widely different singular values (like a planar covariance matrix).
	ok &= Check("graded-symmetric", Make(3, 3, {1000, 0.3f, 0.1f, 0.3f, 1, 0.01f, 0.1f, 0.01f, 0.001f}), true);
	// Symmetric positive semi-definite covariance of a nearly planar point set.
	ok &= Check("covariance", Make(3, 3, {2.5f, 0.7f, 1e-4f, 0.7f, 1.1f, 2e-4f, 1e-4f, 2e-4f, 1e-6f}), true);

	// Failure is reported: an empty matrix and a matrix the iteration cannot
	// converge on (NaN) both return false instead of silently returning garbage.
	{
		Matrix2D U, W, V;
		Matrix2D empty;
		const bool emptyFails = !empty.SVD(&U, &W, &V);
		Matrix2D nan = random(3, 3);
		nan.data[4] = std::numeric_limits<float>::quiet_NaN();
		const bool nanFails = !nan.SVD(&U, &W, &V);
		std::printf("empty fails: %d, NaN fails: %d\n", emptyFails, nanFails);
		ok &= emptyFails && nanFails;
	}
	std::printf("worst relative |A-UWVt| %.3g, worst |UtU-I| or |VtV-I| %.3g, worst relative |W-ref| %.3g\n",
	            worst.reconstruct, worst.ortho, worst.w);
	return ok ? 0 : 1;
}
