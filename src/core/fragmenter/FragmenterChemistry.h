/*
 * Formal charges from an octet count over a Lewis structure found by
 * matching, and which bonds may be cut: a bond only when it belongs to a named
 * class; every other bond is fixed.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_bonding.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_CHEMISTRY_H
#define MMP_FRAGMENTER_CHEMISTRY_H

#include "Fragmenter.h"
#include "FragmenterBonds.h"

#include <optional>
#include <vector>

namespace mmp {
namespace fragmenter {

struct Chemistry {
	std::vector<int> piBonds;      ///< at each atom in the Lewis structure found
	std::vector<int> formalCharge; ///< of each atom; zero where the count does not apply
	/**
	 * Whether the octet count means anything for each atom: false for a
	 * transition metal, a multi-centre bond, a lone hydrogen, a two- or
	 * three-coordinate carbon left short of a pi partner, and a halogen or
	 * noble gas with several neighbours that are not all oxygens.
	 */
	std::vector<bool> octetApplies;
	std::vector<std::optional<CutClass>> cutClass; ///< of each bond; empty for a fixed one
};

/// Cost of cutting one bond of a class, in thousandths. Integers so that two
/// partitions compare exactly and the choice cannot turn on rounding.
int CutCostOf(CutClass cutClass);

struct ChemistryOptions {
	bool allowPolarCuts = false;
	/// Keep only the cuts an adjusted frozen orbital can close: an sp3 carbon
	/// to detach, and no ring bond.
	bool frozenOrbitals = false;
};

Chemistry AssignChemistry(const std::vector<int> & elements, const std::vector<Vec3> & positions,
						  const BondGraph & graph, const ChemistryOptions & options);

} // namespace fragmenter
} // namespace mmp

#endif
