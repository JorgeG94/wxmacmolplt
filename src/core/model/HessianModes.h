/*
 * HessianModes: harmonic normal modes from a Cartesian Hessian, for programs
 * that write the Hessian and the wavenumbers but not the mode vectors.
 */

#ifndef HESSIANMODES_H
#define HESSIANMODES_H

#include <cstddef>
#include <vector>

namespace mmp {

/// Largest molecule ModesFromHessian accepts. The dense diagonalisation is
/// cubic in the atom count; 500 atoms (a 1500 x 1500 matrix) is a few seconds.
constexpr std::size_t kMaxHessianModeAtoms = 500;

struct NormalModes {
	/// One per vibration, in cm^-1, ascending in the signed eigenvalue; an
	/// imaginary wavenumber is negative.
	std::vector<double> wavenumbers;
	/// wavenumbers.size() unit vectors of 3N mass-weighted components (the
	/// Cartesian displacement times sqrt(mass)), one after the other:
	/// vectors[mode * 3N + 3 * atom + xyz]. The sign of each makes its first
	/// component of (nearly) the largest magnitude positive.
	std::vector<double> vectors;
};

/**
 * Mass-weights and symmetrises the Hessian, removes the three translations and
 * the rotations (three, two for a linear molecule, none for an atom) and
 * diagonalises what is left: 3N-6 modes (3N-5 linear, none for an atom).
 *
 * @param hessian 3N x 3N, hartree/bohr^2, row and column 3 * atom + xyz.
 * @param masses N atomic masses in amu.
 * @param coordinates 3N Cartesian coordinates, any length unit.
 * @throws std::invalid_argument if the sizes disagree, a value is not finite,
 *         a mass is not positive or N exceeds kMaxHessianModeAtoms.
 */
NormalModes ModesFromHessian(const std::vector<double> & hessian,
							 const std::vector<double> & masses,
							 const std::vector<double> & coordinates);

} // namespace mmp

#endif
