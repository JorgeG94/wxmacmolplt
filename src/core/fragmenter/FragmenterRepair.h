/*
 * Moving uncuttable units between fragments until no atom carries more than one
 * cut bond. An atom with two is replaced by two caps, a fraction of a bond
 * apart, in any fragment or union of fragments that holds both of its severed
 * neighbours.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_fragmenter.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_REPAIR_H
#define MMP_FRAGMENTER_REPAIR_H

#include "FragmenterBonds.h"

#include <vector>

namespace mmp {
namespace fragmenter {

struct RepairResult {
	int atomsLeft = 0;  ///< still breaking the rule when no move helps
	int atomsMoved = 0; ///< that ended in a different fragment
};

/**
 * A unit is moved only if that lowers the number of such atoms and the fragment
 * left behind stays in one piece. The receiving fragment stays within maxAtoms
 * unless nothing else works.
 *
 * unitOf is the uncuttable unit of each atom, fragment its fragment, both from
 * 0. With apart, cuts are also kept off bonded atoms: two atoms bonded inside a
 * fragment may not both carry one. A frozen orbital needs that.
 */
RepairResult LimitCutsPerAtom(const BondGraph & graph, const std::vector<int> & unitOf,
							  int maxAtoms, std::vector<int> & fragment, bool apart);

} // namespace fragmenter
} // namespace mmp

#endif
