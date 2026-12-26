/*
 *  (c) 2026 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* The orbitals of a set as a list to browse: ordered by energy, with their occupations and their
   place relative to the HOMO and LUMO. */

#ifndef MMP_ORBITAL_LEVELS_H
#define MMP_ORBITAL_LEVELS_H

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

class OrbitalRec;

namespace mmp {

enum class OrbitalSpin { Alpha, Beta };

struct OrbitalLevel {
	long index = 0; ///< position in the set, from 0
	std::optional<double> occupation;
	std::optional<double> energy; ///< Hartree
	std::string symmetry;         ///< empty when not known
	/// 0 for the HOMO, -1 for the HOMO-1, ..., 1 for the LUMO, 2 for the LUMO+1, ... Not set when
	/// the occupations or energies do not define a HOMO (natural orbitals, unknown occupations).
	std::optional<int> frontier;
};

struct OrbitalLevels {
	/// By energy, the lowest first; in the order of the set when it has no energies.
	std::vector<OrbitalLevel> levels;
	/// The entry of levels to show first: the HOMO, or else the last one that is mostly occupied.
	std::optional<std::size_t> start;
	std::optional<double> gap; ///< LUMO - HOMO, Hartree
};

/// Whether the set has separate alpha and beta orbitals.
bool HasBetaOrbitals(const OrbitalRec & orbitals);

/// The orbitals of one spin; for a set without beta orbitals ask for Alpha.
OrbitalLevels LevelsOf(const OrbitalRec & orbitals, OrbitalSpin spin);

/// "HOMO-1", "HOMO", "LUMO", "LUMO+1", ... for OrbitalLevel::frontier.
std::string FrontierName(int frontier);

} // namespace mmp

#endif
