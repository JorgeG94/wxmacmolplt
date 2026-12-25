/*
 * The atom types of the Universal Force Field and their published parameters.
 */

#ifndef MMP_UFFPARAMETERS_H
#define MMP_UFFPARAMETERS_H

#include <string_view>

namespace mmp {

/// Lengths in Angstrom, angles in degrees, energies in kcal/mol.
struct UffParameters {
	int element;            ///< atomic number
	std::string_view label; ///< such as "C_R": the element, its geometry and its oxidation state
	double radius;          ///< of the single bond
	double angle;           ///< the natural angle between two bonds of the atom
	double vdwDistance;     ///< from an atom of the same type to the minimum of their attraction
	double vdwDepth;        ///< of that minimum
	double charge;          ///< effective, for the force constants of bonds and angles
	double sp3Torsion;      ///< barrier of a pair of sp3 atoms
	double sp2Torsion;      ///< barrier parameter of a pair of sp2 atoms
	double electronegativity;

	/// The label's third character: 1 linear, 2 trigonal, R resonant, 3 tetrahedral,
	/// 4 square planar, 6 octahedral, b bridging hydrogen; NUL when there is none.
	char Geometry() const { return label.size() > 2 ? label[2] : '\0'; }
};

/*
 * Each returns null when there is no such type; otherwise the type lives as
 * long as the program. UFF ends at element 103.
 */
const UffParameters * FindUffType(int element, std::string_view label);
/// The first type of the element with that Geometry().
const UffParameters * FindUffTypeByGeometry(int element, char geometry);
/// The element's first type, its only one for most elements.
const UffParameters * FirstUffType(int element);

} // namespace mmp

#endif
