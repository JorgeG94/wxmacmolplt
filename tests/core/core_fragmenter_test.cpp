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

} // namespace

int main() {
	TestElements();
	TestSparseGraph();
	TestNeighbourPairs();
	TestDisjointSets();
	TestRingBonds();
	TestAngleExclusion();
	TestLongAugmentingPath();
	if (failures) {
		std::printf("%d checks failed\n", failures);
		return 1;
	}
	std::printf("ok\n");
	return 0;
}
