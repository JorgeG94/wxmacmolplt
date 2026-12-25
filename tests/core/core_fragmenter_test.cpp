/*
 * The fragmenter: the tests of metalquicha tools/fragmenter's test_frg.f90 at
 * 47a9918, translated (all but paths_are_normalised_and_named_from_the_deck,
 * whose path handling is not part of the core), and the refusals the core adds
 * for input that the Fortran's xyz reader would have caught.
 *
 * Translated from test_frg.f90: Copyright (c) 2025 Jorge Luis Gálvez Vallejo,
 * MIT License (see src/core/fragmenter/LICENSE).
 *
 * Every geometry is written out here, in Angstrom, so a test reads without a
 * file beside it. The chemistry cases are the ones a wrong Lewis structure
 * would get wrong: an anion and a cation, a zwitterionic group that must come
 * out neutral, and an aromatic ring that must not be read as a set of charges.
 */

#include "Fragmenter.h"
#include "FragmenterBonds.h"
#include "FragmenterChemistry.h"
#include "FragmenterElements.h"
#include "FragmenterGraph.h"
#include "FragmenterPartition.h"
#include "FragmenterRepair.h"
#include "FragmenterSets.h"
#include "FragmenterSpatial.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <optional>
#include <string>
#include <vector>

using namespace mmp;
using namespace mmp::fragmenter;

namespace {

int failures = 0;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

struct Molecule {
	std::vector<int> z;
	std::vector<Vec3> at;

	void Add(int element, double x, double y, double zz) {
		z.push_back(element);
		at.push_back({x, y, zz});
	}
};

/// The whole pipeline on one structure, and what it decided on the way.
struct Outcome {
	BondGraph graph;
	Chemistry chemistry;
	std::optional<FragmenterResult> result;
	std::optional<FragmenterRefusal> refusal;
	std::string message;

	const std::vector<Fragment> & Fragments() const { return result->fragmentation.fragments; }
	std::vector<int> FragmentOfAtoms() const {
		std::vector<int> of(graph.AtomCount(), -1);
		for (std::size_t f = 0; f < Fragments().size(); ++f) {
			for (long atom : Fragments()[f].atoms) of[atom] = static_cast<int>(f);
		}
		return of;
	}
};

Outcome Run(const Molecule & molecule, const FragmenterOptions & options = {}) {
	Outcome outcome;
	outcome.graph = BuildBondGraph(molecule.z, molecule.at, options.bondScale);
	outcome.chemistry = AssignChemistry(molecule.z, molecule.at, outcome.graph,
										{options.allowPolarCuts, options.frozenOrbitals});
	try {
		outcome.result = FragmentStructure(molecule.z, molecule.at, options);
	} catch (const FragmenterError & error) {
		outcome.refusal = error.Refusal();
		outcome.message = error.what();
	}
	return outcome;
}

FragmenterOptions Charged(long charge) {
	FragmenterOptions options;
	options.totalCharge = charge;
	return options;
}

long Sum(const std::vector<int> & values, int first, int count) {
	long sum = 0;
	for (int k = first; k < first + count; ++k) sum += values[k];
	return sum;
}

Molecule Acetate() {
	return {{6, 6, 8, 8, 1, 1, 1},
			{{0.00, 0.00, 0.00},
			 {1.52, 0.00, 0.00},
			 {2.15, 1.09, 0.00},
			 {2.15, -1.09, 0.00},
			 {-0.36, 1.03, 0.00},
			 {-0.36, -0.51, 0.89},
			 {-0.36, -0.51, -0.89}}};
}

Molecule Butane() {
	return {{6, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},
			{{0.00, 0.00, 0.00},
			 {1.27, 0.85, 0.00},
			 {2.54, 0.00, 0.00},
			 {3.81, 0.85, 0.00},
			 {0.00, -0.63, 0.89},
			 {0.00, -0.63, -0.89},
			 {-0.90, 0.60, 0.00},
			 {1.27, 1.48, 0.89},
			 {1.27, 1.48, -0.89},
			 {2.54, -0.63, 0.89},
			 {2.54, -0.63, -0.89},
			 {3.81, 1.48, 0.89},
			 {3.81, 1.48, -0.89},
			 {4.71, 0.25, 0.00}}};
}

/// Waters in a row, 2.8 Angstrom apart, each with its hydrogens off the axis.
Molecule WaterChain(int waters) {
	Molecule molecule;
	for (int k = 0; k < waters; ++k) {
		const double x = 2.8 * k;
		molecule.Add(8, x, 0.0, 0.0);
		molecule.Add(1, x, 0.76, 0.59);
		molecule.Add(1, x, -0.76, 0.59);
	}
	return molecule;
}

/// Six ring atoms at 1.39 A with a hydrogen beyond each but the first `bare`.
/// The substituent, if any, comes first in the list.
Molecule SixRing(int firstElement, int substituent, double distance, bool hydrogenOnFirst) {
	const double sixth = std::acos(0.5);
	Molecule molecule;
	if (substituent != 0) molecule.Add(substituent, distance, 0.0, 0.0);
	for (int k = 0; k < 6; ++k) {
		molecule.Add(k == 0 ? firstElement : 6, 1.39 * std::cos(k * sixth),
					 1.39 * std::sin(k * sixth), 0.0);
	}
	for (int k = hydrogenOnFirst ? 0 : 1; k < 6; ++k) {
		molecule.Add(1, 2.48 * std::cos(k * sixth), 2.48 * std::sin(k * sixth), 0.0);
	}
	return molecule;
}

/// A chain of n nodes; costs[k] is the cost of the edge from k to k + 1.
SparseGraph PathGraph(const std::vector<double> & costs) {
	std::vector<Edge> edges;
	for (int k = 0; k < static_cast<int>(costs.size()); ++k) {
		edges.push_back({k, k + 1, costs[k]});
		edges.push_back({k + 1, k, costs[k]});
	}
	return BuildSparseGraph(static_cast<int>(costs.size()) + 1, edges);
}

/// A bare bond graph of n atoms in a row, enough for the repair to walk.
BondGraph ChainGraph(int atoms) {
	std::vector<std::array<int, 2>> bonds;
	for (int k = 0; k + 1 < atoms; ++k) bonds.push_back({k, k + 1});
	return MakeBondGraph(atoms, bonds);
}

std::vector<int> Iota(int n) {
	std::vector<int> values;
	for (int k = 0; k < n; ++k) values.push_back(k);
	return values;
}

// --- The generic pieces -------------------------------------------------------

void TestNeighbourPairs() {
	// A fixed, scattered set of points: a quasi-random sequence in a box several
	// cutoffs wide, so pairs straddle cell boundaries.
	const double cutoff = 1.7;
	std::vector<Vec3> points;
	for (int i = 1; i <= 200; ++i) {
		points.push_back({9.0 * std::fmod(i * 0.754877666, 1.0),
						  7.0 * std::fmod(i * 0.569840291, 1.0),
						  5.0 * std::fmod(i * 0.430159709, 1.0)});
	}
	const std::vector<NeighbourPair> pairs = NeighbourPairs(points, cutoff);
	std::size_t expected = 0;
	for (std::size_t i = 0; i < points.size(); ++i) {
		for (std::size_t j = i + 1; j < points.size(); ++j) {
			if (Norm(Difference(points[i], points[j])) < cutoff) ++expected;
		}
	}
	CHECK(pairs.size() == expected);
	bool ordered = true;
	for (std::size_t k = 0; k < pairs.size(); ++k) {
		const NeighbourPair & p = pairs[k];
		if (std::fabs(Norm(Difference(points[p.first], points[p.second])) - p.distance) > 1e-12 ||
			p.first >= p.second) {
			ordered = false;
		}
		if (k > 0 && (p.first < pairs[k - 1].first ||
					  (p.first == pairs[k - 1].first && p.second <= pairs[k - 1].second))) {
			ordered = false;
		}
	}
	CHECK(ordered);
}

void TestDisjointSets() {
	DisjointSets sets(6);
	sets.Merge(4, 1);
	sets.Merge(5, 4);
	sets.Merge(2, 3);
	int count = 0;
	const std::vector<int> labels = sets.Labels(count);
	CHECK(count == 3);
	CHECK((labels == std::vector<int>{0, 1, 2, 2, 1, 1}));
}

void TestElements() {
	CHECK(AtomicNumber("si") == 14 && AtomicNumber("CL") == 17 && AtomicNumber("Qq") == 0);
	CHECK(ElementSymbol(86) == "Rn" && ElementSymbol(87) == "X");
	CHECK(std::fabs(CovalentRadius(6) - 0.75) < 1e-12);
	CHECK(ValenceElectrons(8) == 6 && IsMetal(26) && IsMetal(11) && !IsMetal(14));
	CHECK(IsIonicMetal(12) && !IsIonicMetal(26));
}

void TestSparseGraph() {
	// Repeated entries are summed and columns ascend, as in pic.
	const SparseGraph graph =
		BuildSparseGraph(3, {{0, 2, 5.0}, {0, 1, 1.0}, {0, 2, 0.5}, {1, 2, 1.0}});
	CHECK((graph.column == std::vector<int>{1, 2, 2}));
	CHECK((graph.value == std::vector<double>{1.0, 5.5, 1.0}));
	CHECK((ShortestDistances(graph, 0) == std::vector<double>{0.0, 1.0, 2.0}));
}

void TestTreeEven() {
	// Ten unit nodes, at most four to a part: three parts is the fewest, and
	// 3 + 3 + 4 the most even way to make them.
	const SparseGraph graph = PathGraph(std::vector<double>(9, 1000.0));
	const Partition partition = PartitionTree(graph, std::vector<int>(10, 1), 4);
	CHECK(partition.count == 3);
	CHECK(CutCost(graph, partition.part) == 2000);
	std::vector<long> sizes;
	for (int p = 0; p < 3; ++p) {
		sizes.push_back(std::count(partition.part.begin(), partition.part.end(), p));
	}
	CHECK(*std::max_element(sizes.begin(), sizes.end()) == 4);
	CHECK(*std::min_element(sizes.begin(), sizes.end()) == 3);
}

void TestTreeCheapEdge() {
	// Six nodes, at most four to a part. The even split cuts the middle edge,
	// but the edge after the second node is cheaper, and cost comes first.
	const SparseGraph graph = PathGraph({3000.0, 1000.0, 3000.0, 3000.0, 3000.0});
	const Partition partition = PartitionTree(graph, std::vector<int>(6, 1), 4);
	CHECK((partition.part == std::vector<int>{0, 0, 1, 1, 1, 1}));
}

void TestTreeOversized() {
	// The middle node alone outweighs the bound: it stands by itself and the
	// rest are partitioned around it.
	const SparseGraph graph = PathGraph(std::vector<double>(4, 1000.0));
	const Partition partition = PartitionTree(graph, {1, 1, 9, 1, 1}, 3);
	CHECK((partition.part == std::vector<int>{0, 0, 1, 2, 2}));
}

void TestGreedyRing() {
	const int n = 12;
	std::vector<Edge> edges;
	for (int k = 0; k < n; ++k) {
		edges.push_back({k, (k + 1) % n, 1000.0});
		edges.push_back({(k + 1) % n, k, 1000.0});
	}
	const BestPartition best =
		PartitionGraph(BuildSparseGraph(n, edges), std::vector<int>(n, 1), 4, nullptr);
	const std::vector<int> & part = best.partition.part;
	CHECK(!best.exact);
	CHECK(best.partition.count == 3);
	for (int p = 0; p < best.partition.count; ++p) {
		CHECK(std::count(part.begin(), part.end(), p) <= 4);
	}
	// On a ring, connected parts mean the label changes exactly once per part.
	int changes = 0;
	for (int k = 0; k < n; ++k) {
		if (part[k] != part[(k + 1) % n]) ++changes;
	}
	CHECK(changes == best.partition.count);
}

// --- Chemistry ----------------------------------------------------------------

void TestRingBonds() {
	// A six-ring with a tail of two. metalquicha refuses a frozen-orbital cut
	// on any bond whose atoms are joined another way, so every ring bond must
	// be told from the tail's bridges.
	const BondGraph graph =
		MakeBondGraph(8, {{0, 1}, {0, 5}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 6}, {6, 7}});
	const std::vector<bool> inRing = RingBonds(graph);
	for (int b = 0; b < 6; ++b) CHECK(inRing[b]);
	CHECK(!inRing[6]);
	CHECK(!inRing[7]);
}

void TestAngleExclusion() {
	// Three carbons, two bonds of 1.54 A and the third pair 1.80 A apart:
	// inside 1.25 times the summed radii, as the bridgeheads of
	// bicyclo[1.1.1]pentane are, and not a bond.
	const std::vector<int> carbons{6, 6, 6};
	CHECK(BuildBondGraph(carbons, {{0.0, 0.0, 0.0}, {1.80, 0.0, 0.0}, {0.90, 1.25, 0.0}}, 1.25)
			  .BondCount() == 2);
	// A real three-membered ring keeps all three.
	CHECK(BuildBondGraph(carbons, {{0.0, 0.0, 0.0}, {1.51, 0.0, 0.0}, {0.755, 1.308, 0.0}}, 1.25)
			  .BondCount() == 3);
}

/// Every other atom listed first, so that the first pass pairs them all one
/// step out of phase and the last pi bond is found only by a path running back
/// along the whole chain: as deep as the molecule is long.
void TestLongAugmentingPath() {
	const int pairs = 20000;
	const int carbons = 2 * pairs;
	std::vector<int> z(carbons, 6);
	std::vector<Vec3> at(carbons);
	auto place = [&](int position, int atom) {
		at[atom] = {1.2 * position, 0.7 * (position % 2), 0.0};
	};
	for (int k = 0; k < pairs; ++k) {
		place(2 * k + 1, k);
		place(2 * k, carbons - 1 - k);
	}
	// One hydrogen on each carbon, two on the ends, so each lacks one bond.
	for (int k = 0; k < carbons; ++k) {
		const int atoms = k == 0 || k == carbons - 1 ? 2 : 1;
		for (int h = 0; h < atoms; ++h) {
			z.push_back(1);
			at.push_back({1.2 * k, 0.7 * (k % 2) + (k % 2 ? 1.0 : -1.0), h * 0.9});
		}
	}
	const Chemistry chemistry = AssignChemistry(z, at, BuildBondGraph(z, at, 1.25), {});
	CHECK(std::count(chemistry.piBonds.begin(), chemistry.piBonds.begin() + carbons, 1) == carbons);
}

// --- One cut bond per atom ----------------------------------------------------

void TestRepairLoneUnit() {
	// Three atoms, three fragments. The middle atom has two cut bonds and its
	// fragment is that one atom, so the only cure is for a fragment to cease to
	// exist. Refusing to empty a fragment once left this unrepaired, and the
	// deck it produced gave an energy of 4.5e15 Hartree.
	std::vector<int> fragment{0, 1, 2};
	const RepairResult repair = LimitCutsPerAtom(ChainGraph(3), Iota(3), 3, fragment, false);
	CHECK(repair.atomsLeft == 0);
	CHECK(fragment[1] == fragment[0] || fragment[1] == fragment[2]);
}

void TestRepairBranch() {
	// Five atoms in a row cut as 2 + 1 + 2: the middle atom carries two cuts.
	// One atom changing sides cures it, either the middle one joining a side or
	// a neighbour joining the middle, and no fragment may pass three.
	std::vector<int> fragment{0, 0, 1, 2, 2};
	const RepairResult repair = LimitCutsPerAtom(ChainGraph(5), Iota(5), 3, fragment, false);
	CHECK(repair.atomsLeft == 0);
	for (int k = 1; k <= 3; ++k) {
		CHECK(fragment[k] == fragment[k - 1] || fragment[k] == fragment[k + 1]);
	}
	CHECK(repair.atomsMoved == 1);
	for (int f = 0; f < 3; ++f) CHECK(std::count(fragment.begin(), fragment.end(), f) <= 3);
}

void TestCutsApart() {
	// Six atoms in a row cut as 2 + 2 + 2. The middle fragment's two atoms are
	// bonded to each other and each carries a cut. With hydrogen caps that is
	// allowed: no atom has two cuts.
	const BondGraph graph = ChainGraph(6);
	std::vector<int> fragment{0, 0, 1, 1, 2, 2};
	RepairResult repair = LimitCutsPerAtom(graph, Iota(6), 4, fragment, false);
	CHECK(repair.atomsLeft == 0 && repair.atomsMoved == 0);
	// With frozen orbitals it is not: metalquicha's two-body expansion then
	// omits a term of the order of a hartree.
	repair = LimitCutsPerAtom(graph, Iota(6), 4, fragment, true);
	CHECK(repair.atomsLeft == 0);
	for (int k = 1; k < 4; ++k) {
		// Three atoms in a row in three different fragments would be two cuts
		// in a row, and a pair in one fragment cut on both sides two at
		// bonded atoms.
		CHECK(!(fragment[k] != fragment[k - 1] && fragment[k + 1] != fragment[k] &&
				fragment[k + 2] != fragment[k + 1]));
		CHECK(!(fragment[k] != fragment[k - 1] && fragment[k + 1] == fragment[k] &&
				fragment[k + 2] != fragment[k + 1]));
	}
}

// --- The pipeline -------------------------------------------------------------

void TestWaterDimer() {
	const Outcome run = Run(WaterChain(2));
	CHECK(run.result);
	if (!run.result) return;
	CHECK(run.graph.BondCount() == 4); // and no hydrogen bond
	CHECK((run.FragmentOfAtoms() == std::vector<int>{0, 0, 0, 1, 1, 1}));
	for (const Fragment & fragment : run.Fragments()) {
		CHECK(fragment.charge == 0 && fragment.multiplicity == 1);
	}
}

void TestAcetate() {
	const Outcome run = Run(Acetate(), Charged(-1));
	CHECK(run.result);
	if (!run.result) return;
	CHECK(run.Fragments()[0].charge == -1);
	// One C=O and one C-O(-): a single pi bond between the three atoms.
	CHECK(Sum(run.chemistry.piBonds, 1, 3) == 2);
}

void TestAmmonium() {
	const double a = 0.59;
	const Molecule ammonium{{7, 1, 1, 1, 1},
							{{0, 0, 0}, {a, a, a}, {a, -a, -a}, {-a, a, -a}, {-a, -a, a}}};
	const Outcome run = Run(ammonium, Charged(1));
	CHECK(run.result);
	CHECK(run.chemistry.formalCharge[0] == 1);
}

void TestNitromethane() {
	// Acetate's frame with nitrogen in place of the carboxylate carbon: N(+)
	// with one N=O and one N-O(-), neutral overall.
	Molecule molecule = Acetate();
	molecule.z[1] = 7;
	molecule.at[1][0] = 1.49;
	const Outcome run = Run(molecule);
	CHECK(run.result);
	CHECK(run.chemistry.formalCharge[1] == 1);
	CHECK(Sum(run.chemistry.formalCharge, 2, 2) == -1);
}

void TestBenzene() {
	FragmenterOptions options;
	options.maxAtoms = 4;
	const Outcome run = Run(SixRing(6, 0, 0.0, true), options);
	CHECK(run.result);
	if (!run.result) return;
	for (int k = 0; k < 6; ++k) CHECK(run.chemistry.piBonds[k] == 1);
	for (const auto & cutClass : run.chemistry.cutClass) CHECK(!cutClass);
	// Asked for fragments of four atoms and given no bond to cut, the ring
	// stays whole and is reported as oversized rather than broken.
	CHECK(run.Fragments().size() == 1 && run.result->report.oversizedFragments == 1);
}

void TestButane() {
	FragmenterOptions options;
	options.maxAtoms = 8;
	const Outcome run = Run(Butane(), options);
	CHECK(run.result);
	if (!run.result) return;
	// The two end bonds would each cut off a methyl by itself, so they are fixed.
	CHECK(run.result->report.cuttableBondCount == 1);
	CHECK((run.result->fragmentation.listedBonds == std::vector<AtomPair>{{1, 2}}));
	CHECK((run.result->cutClasses == std::vector<CutClass>{CutClass::CarbonSp3}));
	CHECK(run.result->fragmentation.hydrogenCaps);
	CHECK(run.result->detachedAtoms.empty());
	// Each half has 25 electrons of its own and one more from its cap.
	for (const Fragment & fragment : run.Fragments()) {
		CHECK(fragment.atoms.size() == 7 && fragment.multiplicity == 1);
	}
}

void TestChargeRefused() {
	// Acetate is -1. Asked to treat it as neutral, the fragmenter must say so.
	const Outcome run = Run(Acetate());
	CHECK(run.refusal == FragmenterRefusal::ChargeMismatch);
	// The message names the charged atom, numbered from 1 as the window shows it.
	CHECK(run.message.find("O3 (-1)") != std::string::npos ||
		  run.message.find("O4 (-1)") != std::string::npos);
}

void TestGroupPairs() {
	// Molecules are grouped two ways, filled to the bound and filled short of
	// it, and the way that leaves fewer of them alone is kept, then the one
	// with fewer groups. Waters in a row, 2.8 A apart, show both.

	// A bound of six atoms fits two waters. Filled short, at five, nothing
	// would be grouped at all; filled whole gives four pairs.
	FragmenterOptions options;
	options.groupAtoms = 6;
	Outcome run = Run(WaterChain(8), options);
	CHECK(run.result && run.Fragments().size() == 4);
	if (run.result) {
		for (const Fragment & fragment : run.Fragments()) CHECK(fragment.atoms.size() == 6);
	}

	// A bound of twelve fits four. Nine waters filled whole are 4 + 4 + 1, one
	// water alone; filled short they are 3 + 3 + 3, and that is kept.
	options.groupAtoms = 12;
	run = Run(WaterChain(9), options);
	CHECK(run.result && run.Fragments().size() == 3);
	if (run.result) {
		for (const Fragment & fragment : run.Fragments()) CHECK(fragment.atoms.size() > 3);
	}

	// Eight waters leave none alone either way, 4 + 4 or 3 + 3 + 2, so the
	// fewer groups win.
	run = Run(WaterChain(8), options);
	CHECK(run.result && run.Fragments().size() == 2);
	if (run.result) {
		for (const Fragment & fragment : run.Fragments()) CHECK(fragment.atoms.size() == 12);
	}
}

void TestFragmentCount() {
	// Eight waters in a row, wanted as four fragments: neighbours pair up.
	FragmenterOptions options;
	options.fragmentCount = 4;
	const Outcome run = Run(WaterChain(8), options);
	CHECK(run.result);
	if (!run.result) return;
	CHECK(run.Fragments().size() == 4);
	for (const Fragment & fragment : run.Fragments()) CHECK(fragment.atoms.size() == 6);
	CHECK(run.result->fragmentation.listedBonds.empty());
	CHECK(run.result->report.wantedFragments == 4);
}

void TestFrozenOrbitals() {
	// Butane cut in the middle. Both ends of the cut are four-coordinate
	// carbons, so the detached one is the lower-numbered: the choice
	// metalquicha makes when a deck names none.
	FragmenterOptions options;
	options.maxAtoms = 8;
	options.frozenOrbitals = true;
	const Outcome run = Run(Butane(), options);
	CHECK(run.result);
	if (!run.result) return;
	CHECK(run.result->fragmentation.listedBonds.size() == 1);
	CHECK((run.result->detachedAtoms == std::vector<long>{1}));
	CHECK(!run.result->fragmentation.hydrogenCaps);
	// One electron moves across the cut instead of two caps being added.
	for (const Fragment & fragment : run.Fragments()) CHECK(fragment.multiplicity == 1);
}

// --- Charges and spins the octet count must not guess --------------------------

void TestPhenoxide() {
	// The oxygen listed first, so that a matching taken in atom order would
	// pair it with its carbon and leave a ring carbon short. The ring must keep
	// its three pi bonds and the oxygen the charge.
	const Outcome run = Run(SixRing(6, 8, 2.75, false), Charged(-1));
	CHECK(run.result);
	if (!run.result) return;
	for (bool applies : run.chemistry.octetApplies) CHECK(applies);
	CHECK(run.chemistry.formalCharge[0] == -1);
	CHECK(!run.result->report.chargeByDifference);
}

/// The octet count must place every atom of the molecule and find the charge.
void ExpectCharge(const Molecule & molecule, long charge, const char * name) {
	const Outcome run = Run(molecule, Charged(charge));
	long sum = 0;
	for (int q : run.chemistry.formalCharge) sum += q;
	const bool placed = std::all_of(run.chemistry.octetApplies.begin(),
									run.chemistry.octetApplies.end(), [](bool a) { return a; });
	if (!run.result || !placed || sum != charge) {
		std::printf("FAIL  %s: %s\n", name, run.message.c_str());
		failures++;
	}
}

void TestChargesStillFound() {
	// Each of these has an atom that looks like one the count cannot place, and
	// is in fact counted correctly.

	// Cyanide: a terminal carbon one pi bond short carries a lone pair.
	ExpectCharge({{6, 7}, {{0, 0, 0}, {1.17, 0, 0}}}, -1, "cyanide");
	// Hydrogen isocyanide: the same carbon, beside a positive nitrogen.
	ExpectCharge({{1, 7, 6}, {{-1.0, 0, 0}, {0, 0, 0}, {1.17, 0, 0}}}, 0, "hydrogen isocyanide");
	// Perchlorate: a halogen with four neighbours, all terminal oxygens.
	const double t = 0.84;
	ExpectCharge({{17, 8, 8, 8, 8}, {{0, 0, 0}, {t, t, t}, {t, -t, -t}, {-t, t, -t}, {-t, -t, t}}},
				 -1, "perchlorate");
	// The ylide H2C=PH3: a three-coordinate carbon short of a partner, beside a
	// four-coordinate phosphorus.
	ExpectCharge({{15, 6, 1, 1, 1, 1, 1},
				  {{0, 0, 0},
				   {1.67, 0, 0},
				   {-0.47, 1.34, 0},
				   {-0.47, -0.67, 1.16},
				   {-0.47, -0.67, -1.16},
				   {2.21, 0.94, 0},
				   {2.21, -0.94, 0}}},
				 0, "the ylide");
	// Pyridine N-oxide, oxygen first: the ring carbon left over takes the
	// nitrogen's lone pair, and the oxygen keeps the negative charge.
	ExpectCharge(SixRing(7, 8, 2.69, false), 0, "pyridine N-oxide");
}

void TestAnionsStayNegative() {
	// An atom left short beside one with a lone pair used to take that pair,
	// which turned an anion into a cation.
	ExpectCharge({{7, 8, 8}, {{0, 0, 0}, {0.65, 1.05, 0}, {0.65, -1.05, 0}}}, -1, "nitrite");
	ExpectCharge({{1, 8, 8}, {{-0.9, 0.3, 0}, {0, 0, 0}, {0.7, -1.25, 0}}}, -1, "hydroperoxide");
	// Pyrazolate: nitrogens first so the matching meets them before the carbons.
	const double fifth = 1.2566370614359172;
	Molecule pyrazolate;
	for (int k = 0; k < 5; ++k) {
		pyrazolate.Add(k < 2 ? 7 : 6, 1.15 * std::cos(k * fifth), 1.15 * std::sin(k * fifth), 0);
	}
	for (int k = 2; k < 5; ++k) {
		pyrazolate.Add(1, 2.23 * std::cos(k * fifth), 2.23 * std::sin(k * fifth), 0);
	}
	ExpectCharge(pyrazolate, -1, "pyrazolate");
	// Azide is linear, and there the central nitrogen does give its pair.
	ExpectCharge({{7, 7, 7}, {{-1.17, 0, 0}, {0, 0, 0}, {1.17, 0, 0}}}, -1, "azide");
}

Molecule ChlorineTrifluoride() {
	return {{17, 9, 9, 9}, {{0, 0, 0}, {1.60, 0, 0}, {0, 1.70, 0}, {0, -1.70, 0}}};
}

void TestDifferenceNeedsTotal() {
	// A fragment whose charge is taken by difference absorbs every error. With
	// no total given that is a guess, so the run must stop and ask.
	CHECK(Run(ChlorineTrifluoride()).refusal == FragmenterRefusal::ChargeNotGiven);
	const Outcome run = Run(ChlorineTrifluoride(), Charged(0));
	CHECK(run.result && run.result->report.chargeByDifference == 0);
}

void TestChlorineTrifluoride() {
	// A halogen with three neighbours that are not oxygens shares electrons
	// over three centres. The count would call the chlorine +2.
	const Outcome run = Run(ChlorineTrifluoride(), Charged(0));
	CHECK(!run.chemistry.octetApplies[0]);
	CHECK(run.result && run.Fragments()[0].charge == 0 &&
		  run.result->report.chargeByDifference == 0);
}

void TestMethylRadical() {
	// A carbon with three neighbours and no pi partner is a cation, an anion or
	// a radical: the count cannot say.
	const Molecule methyl{{6, 1, 1, 1},
						  {{0, 0, 0}, {1.08, 0, 0}, {-0.54, 0.935, 0}, {-0.54, -0.935, 0}}};
	Outcome run = Run(methyl, Charged(0));
	CHECK(run.refusal == FragmenterRefusal::OddElectrons);
	CHECK(!run.chemistry.octetApplies[0]);
	// Neutral by difference, and then allowing open shells is enough.
	FragmenterOptions options = Charged(0);
	options.allowOpenShell = true;
	run = Run(methyl, options);
	CHECK(run.result && run.Fragments()[0].charge == 0 && run.Fragments()[0].multiplicity == 2);
}

void TestDioxygen() {
	// Sixteen electrons: parity says singlet, the molecule is a triplet.
	const Molecule oxygen{{8, 8}, {{0, 0, 0}, {1.21, 0, 0}}};
	Outcome run = Run(oxygen);
	CHECK(run.result && run.result->report.assumedSinglets == 1);
	FragmenterOptions options;
	options.fragmentMultiplicities = {{0, 3}};
	run = Run(oxygen, options);
	CHECK(run.result && run.Fragments()[0].multiplicity == 3 &&
		  run.result->report.assumedSinglets == 0);
	options.fragmentMultiplicities = {{0, 2}};
	CHECK(Run(oxygen, options).refusal == FragmenterRefusal::ImpossibleMultiplicity);
}

/// What the Fortran's xyz reader and command line refuse, which the core must
/// check for itself.
void TestBadInput() {
	auto refusal = [](const std::vector<int> & z, const std::vector<Vec3> & at,
					  const FragmenterOptions & options = {}) {
		try {
			FragmentStructure(z, at, options);
		} catch (const FragmenterError & error) {
			return std::optional<FragmenterRefusal>(error.Refusal());
		}
		return std::optional<FragmenterRefusal>();
	};
	CHECK(refusal({}, {}) == FragmenterRefusal::InvalidInput);
	CHECK(refusal({1}, {}) == FragmenterRefusal::InvalidInput);
	CHECK(refusal({0}, {{0, 0, 0}}) == FragmenterRefusal::UnknownElement);
	CHECK(refusal({87}, {{0, 0, 0}}) == FragmenterRefusal::UnknownElement);
	CHECK(refusal({1}, {{std::nan(""), 0, 0}}) == FragmenterRefusal::BadCoordinate);
	CHECK(refusal({1, 1}, {{0, 0, 0}, {0.05, 0, 0}}) == FragmenterRefusal::CoincidentAtoms);
	FragmenterOptions options;
	options.maxAtoms = -1;
	CHECK(refusal({1}, {{0, 0, 0}}, options) == FragmenterRefusal::InvalidOption);
	options = {};
	options.contactCutoff = 0.0;
	CHECK(refusal({1}, {{0, 0, 0}}, options) == FragmenterRefusal::InvalidOption);
	options = {};
	options.fragmentCount = 2;
	options.groupAtoms = 3;
	CHECK(refusal({1, 1}, {{0, 0, 0}, {0.74, 0, 0}}, options) ==
		  FragmenterRefusal::FragmentCountWithSize);

	// Values whose sums would overflow, on two hydrogen molecules.
	const std::vector<Vec3> pair = {{0, 0, 0}, {0.74, 0, 0}, {0, 9, 0}, {0.74, 9, 0}};
	const std::vector<int> hydrogens = {1, 1, 1, 1};
	for (long value : {std::numeric_limits<long>::min(), std::numeric_limits<long>::max()}) {
		options = {};
		options.totalCharge = value;
		CHECK(refusal(hydrogens, pair, options) == FragmenterRefusal::InvalidOption);
		options = {};
		options.fragmentCharges = {{0, value}, {2, value}};
		CHECK(refusal(hydrogens, pair, options) == FragmenterRefusal::InvalidOption);
		options = {};
		options.fragmentMultiplicities = {{0, value}};
		CHECK(refusal(hydrogens, pair, options) == FragmenterRefusal::InvalidOption);
		options = {};
		options.fragmentCharges = {{value, 0}};
		CHECK(refusal(hydrogens, pair, options) == FragmenterRefusal::NoSuchAtom);
	}
}

} // namespace

int main() {
	TestElements();
	TestSparseGraph();
	TestNeighbourPairs();
	TestDisjointSets();
	TestRingBonds();
	TestAngleExclusion();
	TestLongAugmentingPath();
	TestTreeEven();
	TestTreeCheapEdge();
	TestTreeOversized();
	TestGreedyRing();
	TestRepairLoneUnit();
	TestRepairBranch();
	TestCutsApart();
	TestWaterDimer();
	TestAcetate();
	TestAmmonium();
	TestNitromethane();
	TestBenzene();
	TestButane();
	TestChargeRefused();
	TestFragmentCount();
	TestGroupPairs();
	TestPhenoxide();
	TestMethylRadical();
	TestDioxygen();
	TestChargesStillFound();
	TestChlorineTrifluoride();
	TestFrozenOrbitals();
	TestAnionsStayNegative();
	TestDifferenceNeedsTotal();
	TestBadInput();
	if (failures) {
		std::printf("%d checks failed\n", failures);
		return 1;
	}
	std::printf("ok\n");
	return 0;
}
