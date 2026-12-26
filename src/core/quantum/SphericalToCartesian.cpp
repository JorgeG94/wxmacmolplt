/*
 *  (c) 2026 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#include "SphericalToCartesian.h"

#include <array>
#include <cassert>
#include <cmath>
#include <map>

namespace mmp {
namespace {

using Powers = std::array<int, 3>; ///< the powers of x, y and z
using Polynomial = std::map<Powers, double>;

/// The Cartesian functions of the shells s to i in the internal order (see the labels in
/// BasisSet.cpp and the ShellAngular functions in MOAmplitude.cpp).
const std::vector<Powers> & CartesianShell(int l) {
	static const std::array<std::vector<Powers>, kMaxSphericalL + 1> shells = {{
		{{0, 0, 0}},
		{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
		{{2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}},
		{{3, 0, 0},
		 {0, 3, 0},
		 {0, 0, 3},
		 {2, 1, 0},
		 {2, 0, 1},
		 {1, 2, 0},
		 {0, 2, 1},
		 {1, 0, 2},
		 {0, 1, 2},
		 {1, 1, 1}},
		{{4, 0, 0},
		 {0, 4, 0},
		 {0, 0, 4},
		 {3, 1, 0},
		 {3, 0, 1},
		 {1, 3, 0},
		 {0, 3, 1},
		 {1, 0, 3},
		 {0, 1, 3},
		 {2, 2, 0},
		 {2, 0, 2},
		 {0, 2, 2},
		 {2, 1, 1},
		 {1, 2, 1},
		 {1, 1, 2}},
		{{5, 0, 0}, {0, 5, 0}, {0, 0, 5}, {4, 1, 0}, {4, 0, 1}, {1, 4, 0}, {0, 4, 1},
		 {1, 0, 4}, {0, 1, 4}, {3, 2, 0}, {3, 0, 2}, {2, 3, 0}, {0, 3, 2}, {2, 0, 3},
		 {0, 2, 3}, {3, 1, 1}, {1, 3, 1}, {1, 1, 3}, {2, 2, 1}, {2, 1, 2}, {1, 2, 2}},
		{{6, 0, 0}, {0, 6, 0}, {0, 0, 6}, {5, 1, 0}, {5, 0, 1}, {1, 5, 0}, {0, 5, 1},
		 {1, 0, 5}, {0, 1, 5}, {4, 2, 0}, {4, 0, 2}, {2, 4, 0}, {0, 4, 2}, {2, 0, 4},
		 {0, 2, 4}, {4, 1, 1}, {1, 4, 1}, {1, 1, 4}, {3, 3, 0}, {3, 0, 3}, {0, 3, 3},
		 {3, 2, 1}, {3, 1, 2}, {2, 3, 1}, {1, 3, 2}, {2, 1, 3}, {1, 2, 3}, {2, 2, 2}},
	}};
	return shells[l];
}

Polynomial Product(const Polynomial & a, const Polynomial & b) {
	Polynomial result;
	for (const auto & [p, ca] : a)
		for (const auto & [q, cb] : b) result[{p[0] + q[0], p[1] + q[1], p[2] + q[2]}] += ca * cb;
	return result;
}

/// fa*a + fb*b
Polynomial Sum(double fa, const Polynomial & a, double fb, const Polynomial & b) {
	Polynomial result;
	for (const auto & [p, c] : a) result[p] += fa * c;
	for (const auto & [p, c] : b) result[p] += fb * c;
	return result;
}

/// (2n-1)!!, 1 for n = 0
double OddFactorial(int n) {
	double result = 1.0;
	for (int k = 2 * n - 1; k > 1; k -= 2) result *= k;
	return result;
}

/// The overlap of x^p and x^q times the same Gaussian, up to a factor that depends only on
/// the total power.
double Overlap(const Powers & p, const Powers & q) {
	double result = 1.0;
	for (int axis = 0; axis < 3; axis++) {
		const int power = p[axis] + q[axis];
		if (power % 2) return 0.0;
		result *= OddFactorial(power / 2);
	}
	return result;
}

/// The part of the solid harmonic that depends on z and r: the associated Legendre function
/// without its (x,y) factor, by the recursion in l.
Polynomial LegendrePart(int l, int m) {
	const Polynomial z = {{{0, 0, 1}, 1.0}};
	const Polynomial r2 = {{{2, 0, 0}, 1.0}, {{0, 2, 0}, 1.0}, {{0, 0, 2}, 1.0}};
	Polynomial previous, current = {{{0, 0, 0}, 1.0}};
	for (int k = m + 1; k <= l; k++) {
		Polynomial next = Sum((2.0 * k - 1.0) / (k - m), Product(z, current),
							  -(k + m - 1.0) / (k - m), Product(r2, previous));
		previous = std::move(current);
		current = std::move(next);
	}
	return current;
}

/// For each function of the spherical shell its coefficients over the Cartesian shell.
std::vector<std::vector<double>> BuildTransform(int l) {
	const std::vector<Powers> & cartesian = CartesianShell(l);
	const Polynomial x = {{{1, 0, 0}, 1.0}}, y = {{{0, 1, 0}, 1.0}};
	std::vector<std::vector<double>> rows;
	// The real and imaginary parts of (x+iy)^m
	Polynomial cosine = {{{0, 0, 0}, 1.0}}, sine;
	for (int m = 0; m <= l; m++) {
		const Polynomial legendre = LegendrePart(l, m);
		for (const Polynomial * angular : {&cosine, &sine}) {
			if (m == 0 && angular == &sine) continue;
			const Polynomial harmonic = Product(legendre, *angular);
			double norm = 0.0;
			for (const auto & [p, cp] : harmonic)
				for (const auto & [q, cq] : harmonic) norm += cp * cq * Overlap(p, q);
			std::vector<double> row;
			for (const Powers & p : cartesian) {
				const auto term = harmonic.find(p);
				row.push_back(
					term == harmonic.end() ? 0.0 : term->second * std::sqrt(Overlap(p, p) / norm));
			}
			rows.push_back(std::move(row));
		}
		Polynomial nextCosine = Sum(1.0, Product(x, cosine), -1.0, Product(y, sine));
		sine = Sum(1.0, Product(y, cosine), 1.0, Product(x, sine));
		cosine = std::move(nextCosine);
	}
	return rows;
}

const std::vector<std::vector<double>> & Transform(int l) {
	static const auto transforms = [] {
		std::array<std::vector<std::vector<double>>, kMaxSphericalL + 1> result;
		for (int i = 0; i <= kMaxSphericalL; i++) result[i] = BuildTransform(i);
		return result;
	}();
	return transforms[l];
}

} // namespace

std::vector<float> SphericalToCartesian(int l, const float * spherical) {
	assert(l >= 0 && l <= kMaxSphericalL);
	const std::vector<std::vector<double>> & transform = Transform(l);
	std::vector<double> sum(CartesianShell(l).size(), 0.0);
	for (size_t m = 0; m < transform.size(); m++)
		for (size_t i = 0; i < sum.size(); i++) sum[i] += spherical[m] * transform[m][i];
	return std::vector<float>(sum.begin(), sum.end());
}

} // namespace mmp
