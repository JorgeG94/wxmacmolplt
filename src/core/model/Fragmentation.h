/*
 * The fragments of a fragmented calculation (metalquicha, GAMESS FMO): which
 * atoms each fragment holds and which bonds the fragmentation cuts. Plain
 * values with pure questions about them; a Frame holds one, and the scene
 * colours by it.
 */

#ifndef FRAGMENTATION_H
#define FRAGMENTATION_H

#include "MyTypes.h"

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace mmp {

struct Fragment {
	std::vector<long> atoms; ///< ascending, without repeats, counted from 0
	long charge = 0;
	long multiplicity = 1;

	bool operator==(const Fragment & other) const {
		return atoms == other.atoms && charge == other.charge && multiplicity == other.multiplicity;
	}
};

/// A bond the input lists, the lower atom first.
using AtomPair = std::pair<long, long>;

/**
 * Fragments may overlap, and need not hold every atom. None is empty. The
 * atom indices are those of the frame that holds the object, so every change
 * of its atom list must be repeated here (InsertAtom, DeleteAtom, MoveAtom).
 */
struct Fragmentation {
	std::vector<Fragment> fragments;
	std::vector<AtomPair> listedBonds; ///< ascending, without repeats
	/// Cut bonds are capped with a hydrogen (metalquicha). GAMESS FMO does not.
	bool hydrogenCaps = false;

	bool Empty() const { return fragments.empty(); }
	/// Whether this is consistent for a frame of this many atoms: every list
	/// ascending and without repeats, no fragment empty, every index in range.
	bool FitsAtoms(std::size_t atoms) const;
	bool IsListed(long atom1, long atom2) const;

	/// An atom was inserted before index: it is in no fragment.
	void InsertAtom(long index);
	/// The atom at index was removed; a fragment left empty is removed too.
	void DeleteAtom(long index);
	/// The atom at from now stands at to, the ones between moved by one.
	void MoveAtom(long from, long to);

	bool operator==(const Fragmentation & other) const {
		return fragments == other.fragments && listedBonds == other.listedBonds &&
			   hydrogenCaps == other.hydrogenCaps;
	}
};

/// For each atom, the fragments that hold it, ascending.
using FragmentMembership = std::vector<std::vector<long>>;
FragmentMembership MembershipOf(const Fragmentation & fragmentation, std::size_t atoms);

/**
 * Whether the fragmentation severs a bond: its ends are not in the same set of
 * fragments (metalquicha's bond_is_broken, which makes overlapping fragments
 * come out right). Hydrogen bonds are never cut.
 */
bool IsCutBond(const FragmentMembership & membership, long atom1, long atom2,
			   BondOrder order = BondOrder::kSingleBond);

/// The cut bonds the fragmentation does not list; metalquicha adds no
/// hydrogen at them. Empty when caps are not hydrogens (FMO lists none).
std::vector<AtomPair> UnlistedCutBonds(const Fragmentation & fragmentation,
									   const FragmentMembership & membership,
									   const std::vector<Bond> & bonds);

/// For each fragment, the number of cut bonds with exactly one end in it.
std::vector<long> CutBondCounts(const Fragmentation & fragmentation,
								const FragmentMembership & membership,
								const std::vector<Bond> & bonds);

/**
 * A colour (0 to colors - 1) for each fragment, the same for fragments joined
 * by a cut bond only when they have more neighbours than there are colours.
 * Each takes, in order, the first free colour from its own number on, so a
 * chain goes through the whole palette.
 */
std::vector<std::size_t> FragmentColorIndices(const Fragmentation & fragmentation,
											  const FragmentMembership & membership,
											  const std::vector<Bond> & bonds, std::size_t colors);

/// A hydrogen cap: at the atom kept, standing in for the bond to the atom gone.
struct FragmentCap {
	long kept;
	long gone;
};

/**
 * The caps of the term made of the picked fragments, as metalquicha places
 * them: a listed bond that is cut and has exactly one end in the union of the
 * picked fragments gets one. So two neighbouring fragments keep the bond
 * between them. Empty when caps are not hydrogens. Indices out of range in
 * picked are ignored.
 */
std::vector<FragmentCap> HydrogenCaps(const Fragmentation & fragmentation,
									  const FragmentMembership & membership,
									  const std::vector<long> & picked);

/// Which atoms belong to one of the picked fragments.
std::vector<bool> UnionOfFragments(const Fragmentation & fragmentation, std::size_t atoms,
								   const std::vector<long> & picked);

/// The formula of the atoms in Hill order: C, H, then the other symbols
/// alphabetically; all alphabetically without carbon. Atomic numbers in.
std::string HillFormula(const std::vector<int> & atomicNumbers);

/// From one fragment id per atom (GAMESS FMO, ids from 1; an id below 1 is in
/// no fragment). Ids no atom has are skipped, and no caps are hydrogens.
Fragmentation FragmentationFromIds(const std::vector<long> & ids);

} // namespace mmp

#endif
