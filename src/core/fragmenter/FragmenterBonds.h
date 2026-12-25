/*
 * The covalent bond graph, from covalent radii.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_bonding.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_BONDS_H
#define MMP_FRAGMENTER_BONDS_H

#include "FragmenterMath.h"

#include <array>
#include <vector>

namespace mmp {
namespace fragmenter {

struct Neighbour {
	int atom;
	int bond; ///< index into BondGraph::bonds
};

/// The neighbours of one atom, ascending; valid while its graph is.
struct NeighbourRange {
	const Neighbour * first;
	const Neighbour * last;
	const Neighbour * begin() const { return first; }
	const Neighbour * end() const { return last; }
	const Neighbour & operator[](int k) const { return first[k]; }
};

struct BondGraph {
	std::vector<std::array<int, 2>> bonds; ///< lower atom first, ascending
	std::vector<double> lengths;           ///< Angstrom; empty for a graph given by hand
	std::vector<int> start;                ///< of each atom's neighbours; one more than atoms
	std::vector<Neighbour> adjacency;
	std::vector<int> molecule; ///< of each atom, numbered by each molecule's lowest atom
	int moleculeCount = 0;

	int AtomCount() const { return static_cast<int>(molecule.size()); }
	int BondCount() const { return static_cast<int>(bonds.size()); }
	int Degree(int atom) const { return start[atom + 1] - start[atom]; }
	NeighbourRange Neighbours(int atom) const {
		return {adjacency.data() + start[atom], adjacency.data() + start[atom + 1]};
	}
};

/// The graph of these bonds, which must be ascending, each with its lower atom first.
BondGraph MakeBondGraph(int atoms, std::vector<std::array<int, 2>> bonds);

/// Two atoms closer than this, in Angstrom, are a mistake in the geometry.
constexpr double kMinSeparation = 0.1;

/**
 * Bonds two atoms closer than bondScale times the sum of their covalent radii.
 * Two metals are bonded only inside the plain sum, and an alkali or
 * alkaline-earth atom never: it is a bare ion. Throws FragmenterError when two
 * atoms are at the same place. The elements must be in the table and the
 * coordinates finite.
 */
BondGraph BuildBondGraph(const std::vector<int> & elements, const std::vector<Vec3> & positions,
						 double bondScale);

/**
 * For each bond, whether its two atoms are also joined by another path, that
 * is, whether it is not a bridge. Without recursion, so that a long chain
 * cannot exhaust the stack.
 */
std::vector<bool> RingBonds(const BondGraph & graph);

} // namespace fragmenter
} // namespace mmp

#endif
