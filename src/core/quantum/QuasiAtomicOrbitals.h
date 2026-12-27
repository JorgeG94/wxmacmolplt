/*
 *  (c) 2026 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Quasi-atomic orbitals (QUAOs): what each one is, from the labels metalquicha writes in a Molden
   file, and which orbital of the neighboring atom it is bonded to. */

#ifndef MMP_QUASI_ATOMIC_ORBITALS_H
#define MMP_QUASI_ATOMIC_ORBITALS_H

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

class BasisSet;
class Frame;
class OrbitalRec;

namespace mmp {

enum class QuasiAtomicKind {
	Core,
	Sigma,
	Pi,
	LonePair,
	BondingLonePair, ///< nearly doubly occupied, but in a strong bond
	Radical,
	PartialLonePair,
	PartlyEmpty,
	BondingEmpty, ///< nearly empty, but in a strong bond
	Empty,
	Unclassified
};

/// One end of a label: "O1" is atom 0.
struct QuasiAtomicCenter {
	long atom = 0;    ///< index in the frame, from 0
	std::string name; ///< as in the label, counting from 1
};

struct QuasiAtomicOrbital {
	QuasiAtomicKind kind = QuasiAtomicKind::Unclassified;
	char shell = 0; ///< 's', 'p', 'd' or 'f' for a lone pair, 0 for the others
	std::optional<QuasiAtomicCenter> center;  ///< not set for a core orbital
	std::optional<QuasiAtomicCenter> partner; ///< the atom it is bonded to most strongly
};

/// The other orbital of a bond.
struct BondPartner {
	std::size_t orbital = 0; ///< index in the set
	/// Whether one of the two has to change sign for them to add up between the atoms. The file
	/// chooses the sign of each on its own.
	bool oppositeSign = false;
};

/// What the alpha orbitals of the set are, in its order. Empty unless every label is one of a
/// quasi-atomic or core orbital, and at least one is quasi-atomic.
std::vector<QuasiAtomicOrbital> QuasiAtomicOrbitalsOf(const OrbitalRec & orbitals, long numAtoms);

/// "sigma bond", "p lone pair", ...
std::string KindName(const QuasiAtomicOrbital & orbital);

/// The orbital of the partner atom that makes the bond with orbital index. The labels name only the
/// atom: where several orbitals fit (the two pi bonds of a triple bond), it is the one that shares
/// most space with this one. quaos is what QuasiAtomicOrbitalsOf gives for the set.
std::optional<BondPartner> FindBondPartner(const std::vector<QuasiAtomicOrbital> & quaos,
										   std::size_t index, const Frame & frame,
										   const OrbitalRec & orbitals, const BasisSet & basis);

} // namespace mmp

#endif
