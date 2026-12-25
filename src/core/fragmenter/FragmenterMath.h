/*
 * Three-vectors, summed in the order the Fortran sums them. Several choices
 * (which way a plane cuts, which of two points comes first) turn on the last
 * digit, so these are not to be rearranged.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (intrinsics of gfortran).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_MATH_H
#define MMP_FRAGMENTER_MATH_H

#include <array>
#include <cmath>

namespace mmp {
namespace fragmenter {

using Vec3 = std::array<double, 3>;

inline Vec3 Difference(const Vec3 & a, const Vec3 & b) {
	return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline double Dot(const Vec3 & a, const Vec3 & b) {
	double sum = 0.0;
	for (int k = 0; k < 3; ++k) sum += a[k] * b[k];
	return sum;
}

/// gfortran's norm2: scaled by the largest component seen, from a scale of one.
/// The plain square root of the sum of squares differs in the last digit.
inline double Norm(const Vec3 & v) {
	double scale = 1.0;
	double sum = 0.0;
	for (double x : v) {
		if (x == 0.0) continue;
		const double size = std::fabs(x);
		if (scale < size) {
			const double ratio = scale / size;
			sum = 1.0 + sum * (ratio * ratio);
			scale = size;
		} else {
			const double ratio = size / scale;
			sum += ratio * ratio;
		}
	}
	return scale * std::sqrt(sum);
}

} // namespace fragmenter
} // namespace mmp

#endif
