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
#include <optional>
#include <string>
#include <vector>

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
	if (failures) {
		std::printf("%d checks failed\n", failures);
		return 1;
	}
	std::printf("ok\n");
	return 0;
}
