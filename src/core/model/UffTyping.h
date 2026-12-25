/*
 * Which atom types of the Universal Force Field the atoms of a frame have, and
 * the bond orders its bond lengths depend on.
 *
 * The orders of a frame's bonds are often guessed from distances: they are
 * never aromatic, and a benzene of 1.39 Angstrom has six single bonds. So the
 * number of neighbours and the shape around an atom come first here, and the
 * orders of the frame say only what those leave open.
 */

#ifndef MMP_UFFTYPING_H
#define MMP_UFFTYPING_H

#include "UffParameters.h"

#include <cstddef>
#include <vector>

class Frame;

namespace mmp {

struct UffBond {
	std::size_t atom1;
	std::size_t atom2;
	double order; ///< 1.5 in an aromatic ring, 1.41 in an amide
};

struct UffNeighbour {
	std::size_t atom;
	std::size_t bond; ///< to it: an index into UffTopology::bonds
};

struct UffTopology {
	std::vector<const UffParameters *> types; ///< per atom, never null
	/// Every bonded pair once. Hydrogen bonds are not among them.
	std::vector<UffBond> bonds;
	std::vector<std::vector<UffNeighbour>> neighbours; ///< per atom, in the order of the bonds
};

/**
 * Formal charges are unknown to a frame and do not matter. An atom that lacks
 * hydrogens is typed by the bonds it has.
 *
 * @throws mmp::Error for an element UFF does not have (above 103) or a
 *         coordinate that is not finite.
 */
UffTopology PerceiveUffTopology(const ::Frame & frame);

} // namespace mmp

#endif
