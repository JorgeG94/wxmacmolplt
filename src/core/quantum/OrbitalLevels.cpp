/*
 *  (c) 2026 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#include "OrbitalLevels.h"

#include "MyTypes.h"

#include <algorithm>
#include <cmath>

namespace mmp {
namespace {

/// Occupations this close to 0, 1 or 2 are taken as whole.
constexpr double kWholeOccupation = 1.0e-3;

/// The occupation of orbital index of a set that stores only how many orbitals are occupied.
std::optional<double> CountedOccupation(const OrbitalRec & orbitals, OrbitalSpin spin, long index) {
	const long orbital = index + orbitals.getStartingOrbitalOffset();
	const bool inAlpha = orbital < orbitals.getNumOccupiedAlphaOrbitals();
	const bool inBeta = orbital < orbitals.getNumOccupiedBetaOrbitals();
	switch (orbitals.getOrbitalWavefunctionType()) {
		case TypeOfWavefunction::RHF:
			return inAlpha ? 2.0 : 0.0;
		case TypeOfWavefunction::ROHF:
			return (inAlpha ? 1.0 : 0.0) + (inBeta ? 1.0 : 0.0);
		case TypeOfWavefunction::UHF:
			return (spin == OrbitalSpin::Beta ? inBeta : inAlpha) ? 1.0 : 0.0;
		default:
			return std::nullopt;
	}
}

} // namespace

bool HasBetaOrbitals(const OrbitalRec & orbitals) {
	if (orbitals.getNumBetaOrbitals() <= 0 ||
		orbitals.getOrbitalType() == TypeOfOrbital::NaturalOrbital)
		return false;
	// Other wavefunctions keep a second set of orbitals there, not the beta spin. A Molden file
	// does not name its wavefunction.
	const TypeOfWavefunction type = orbitals.getOrbitalWavefunctionType();
	return type == TypeOfWavefunction::UHF || type == TypeOfWavefunction::unknownWavefunction;
}

OrbitalLevels LevelsOf(const OrbitalRec & orbitals, OrbitalSpin spin) {
	const bool beta = spin == OrbitalSpin::Beta;
	const long count = beta ? orbitals.getNumBetaOrbitals() : orbitals.getNumAlphaOrbitals();
	const std::vector<float> & energies = beta ? orbitals.EnergyB : orbitals.Energy;
	const std::vector<float> & occupations =
		beta ? orbitals.OrbOccupationB : orbitals.OrbOccupation;
	const std::vector<std::string> & symmetries = beta ? orbitals.SymTypeB : orbitals.SymType;
	const auto has = [count](const auto & values) {
		return count > 0 && values.size() >= static_cast<std::size_t>(count);
	};
	// Programs write zeros for orbitals without an energy.
	const bool hasEnergies =
		has(energies) &&
		std::any_of(energies.begin(), energies.begin() + count, [](float e) { return e != 0.0f; });

	OrbitalLevels result;
	bool whole = true; // every occupation is known and is 0, 1 or 2
	double most = 0.0;
	for (long i = 0; i < count; i++) {
		OrbitalLevel level;
		level.index = i;
		if (has(occupations))
			level.occupation = occupations[i];
		else
			level.occupation = CountedOccupation(orbitals, spin, i);
		if (hasEnergies) level.energy = energies[i];
		if (has(symmetries)) level.symmetry = symmetries[i];
		whole = whole && level.occupation &&
				std::fabs(*level.occupation - std::round(*level.occupation)) < kWholeOccupation;
		most = std::max(most, level.occupation.value_or(0.0));
		result.levels.push_back(std::move(level));
	}
	if (hasEnergies)
		std::stable_sort(
			result.levels.begin(), result.levels.end(),
			[](const OrbitalLevel & a, const OrbitalLevel & b) { return *a.energy < *b.energy; });

	std::optional<std::size_t> homo, lumo;
	for (std::size_t i = 0; i < result.levels.size(); i++) {
		const double occupation = result.levels[i].occupation.value_or(0.0);
		if (most > 0.0 && occupation > 0.5 * most) result.start = i;
		if (occupation > 0.5)
			homo = i;
		else if (!lumo)
			lumo = i;
	}
	// An empty orbital below an occupied one (an excited determinant) leaves no HOMO to name.
	const bool ordered = homo && (!lumo || *lumo > *homo);
	if (hasEnergies && whole && ordered &&
		orbitals.getOrbitalType() != TypeOfOrbital::NaturalOrbital) {
		result.start = homo;
		for (std::size_t i = 0; i < result.levels.size(); i++)
			result.levels[i].frontier = static_cast<int>(i) - static_cast<int>(*homo);
		if (lumo) result.gap = *result.levels[*lumo].energy - *result.levels[*homo].energy;
	}
	return result;
}

std::string FrontierName(int frontier) {
	if (frontier == 0) return "HOMO";
	if (frontier < 0) return "HOMO" + std::to_string(frontier);
	if (frontier == 1) return "LUMO";
	return "LUMO+" + std::to_string(frontier - 1);
}

} // namespace mmp
