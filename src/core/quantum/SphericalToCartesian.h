/*
 *  (c) 2026 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Orbital coefficients over spherical harmonic functions, rewritten over the Cartesian functions
   that the grids, densities and potentials are computed with. */

#ifndef MMP_SPHERICAL_TO_CARTESIAN_H
#define MMP_SPHERICAL_TO_CARTESIAN_H

#include <vector>

namespace mmp {

/// The largest angular momentum handled (i shells).
constexpr int kMaxSphericalL = 6;

/// Rewrites the coefficients of one spherical shell of angular momentum l (0 to kMaxSphericalL).
/// spherical holds 2l+1 coefficients of the normalized real functions in the order
/// m = 0, +1, -1, +2, -2, ..., without the Condon-Shortley phase. The result holds the coefficients
/// of the (l+1)(l+2)/2 individually normalized Cartesian functions, in the order the shell types
/// DShell to IShell use. The function they describe is the same one.
std::vector<float> SphericalToCartesian(int l, const float * spherical);

} // namespace mmp

#endif
