/*
 * Checks the list of orbitals the Orbitals window shows: order, occupations,
 * HOMO and LUMO, and which sets have beta orbitals.
 *
 * Usage: core_orbital_levels_test
 */

#include "Globals.h"
#include "MyTypes.h"
#include "OrbitalLevels.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using mmp::LevelsOf;
using mmp::OrbitalLevels;
using mmp::OrbitalSpin;

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static bool Near(const std::optional<double> & value, double expected) {
	return value && std::fabs(*value - expected) < 1.0e-6;
}

/// A set as the Molden reader makes it: the wavefunction is not known.
static OrbitalRec MoldenSet(const std::vector<float> & energies,
							const std::vector<float> & occupations) {
	const long count = static_cast<long>(energies.size());
	OrbitalRec set(count, 0, count);
	set.Energy = energies;
	set.OrbOccupation = occupations;
	set.NumOccupiedAlphaOrbs = count; // what the reader sets, whatever the occupations are
	return set;
}

static void CheckMolden() {
	// Grouped by symmetry, so not in the order of the energies
	const OrbitalRec set = MoldenSet({-1.0f, -0.5f, 0.3f, -0.7f, 0.1f}, {2, 2, 0, 2, 0});
	const OrbitalLevels list = LevelsOf(set, OrbitalSpin::Alpha);
	std::vector<long> order;
	std::string names;
	for (const mmp::OrbitalLevel & level : list.levels) {
		order.push_back(level.index);
		names += (level.frontier ? mmp::FrontierName(*level.frontier) : "none") + " ";
	}
	Check(order == std::vector<long>{0, 3, 1, 4, 2}, "orbitals are ordered by energy");
	Check(names == "HOMO-2 HOMO-1 HOMO LUMO LUMO+1 ", "the HOMO follows from the occupations");
	Check(list.start == std::size_t(2), "the HOMO is shown first");
	Check(Near(list.gap, 0.6), "the gap is the LUMO less the HOMO");
	Check(!mmp::HasBetaOrbitals(set), "a restricted set has no beta orbitals");
}

static void CheckBeta() {
	OrbitalRec set(3, 3, 3);
	set.Energy = {-1.0f, -0.6f, 0.2f};
	set.EnergyB = {-0.9f, 0.1f, 0.3f};
	set.OrbOccupation = {1, 1, 0};
	set.OrbOccupationB = {1, 0, 0};
	Check(mmp::HasBetaOrbitals(set), "a Molden set with beta orbitals has them");
	Check(LevelsOf(set, OrbitalSpin::Alpha).start == std::size_t(1), "alpha HOMO");
	const OrbitalLevels beta = LevelsOf(set, OrbitalSpin::Beta);
	Check(beta.start == std::size_t(0) && Near(beta.gap, 1.0), "beta HOMO and gap");

	set.setOrbitalWavefunctionType(TypeOfWavefunction::MCSCF);
	Check(!mmp::HasBetaOrbitals(set), "the second set of an MCSCF is not the beta spin");
}

static void CheckCountedOccupations() {
	OrbitalRec set(4, 0, 4);
	set.Energy = {-2.0f, -1.0f, 0.1f, 0.2f};
	set.OrbOccupation = {};
	set.setOrbitalWavefunctionType(TypeOfWavefunction::ROHF);
	set.NumOccupiedAlphaOrbs = 2;
	set.NumOccupiedBetaOrbs = 1;
	const OrbitalLevels open = LevelsOf(set, OrbitalSpin::Alpha);
	Check(Near(open.levels[0].occupation, 2) && Near(open.levels[1].occupation, 1) &&
			  Near(open.levels[2].occupation, 0) && open.start == std::size_t(1),
		  "ROHF occupations follow from the numbers of alpha and beta electrons");
	// The set may start after the core orbitals.
	set.setStartingOrbitalOffset(1);
	Check(LevelsOf(set, OrbitalSpin::Alpha).start == std::size_t(0),
		  "orbitals left out at the start count as occupied");
}

static void CheckNoFrontier() {
	OrbitalRec natural = MoldenSet({0, 0, 0, 0}, {1.98f, 1.7f, 0.3f, 0.02f});
	const OrbitalLevels list = LevelsOf(natural, OrbitalSpin::Alpha);
	Check(!list.levels[1].frontier && !list.gap && !list.levels[1].energy,
		  "fractional occupations and zero energies give no HOMO");
	Check(list.start == std::size_t(1), "the last mostly occupied orbital is shown first");

	const OrbitalLevels excited =
		LevelsOf(MoldenSet({-1.0f, -0.5f, 0.1f}, {2, 0, 2}), OrbitalSpin::Alpha);
	Check(!excited.levels[2].frontier && !excited.gap, "an excited determinant has no HOMO");

	OrbitalRec unknown = MoldenSet({-1.0f, 0.5f}, {});
	const OrbitalLevels bare = LevelsOf(unknown, OrbitalSpin::Alpha);
	Check(bare.levels.size() == 2 && !bare.levels[0].occupation && !bare.start,
		  "a file without occupations has none");
	Check(LevelsOf(OrbitalRec(), OrbitalSpin::Alpha).levels.empty(), "an empty set");

	const OrbitalLevels full = LevelsOf(MoldenSet({-1.0f, -0.5f}, {2, 2}), OrbitalSpin::Alpha);
	Check(full.start == std::size_t(1) && !full.gap, "only occupied orbitals: a HOMO, no gap");
}

int main() {
	CheckMolden();
	CheckBeta();
	CheckCountedOccupations();
	CheckNoFrontier();
	printf("%d failure(s)\n", gFailures);
	return gFailures ? 1 : 0;
}
