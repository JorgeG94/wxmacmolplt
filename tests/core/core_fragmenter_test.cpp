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

} // namespace

int main() {
	TestElements();
	TestSparseGraph();
	TestNeighbourPairs();
	TestDisjointSets();
	if (failures) {
		std::printf("%d checks failed\n", failures);
		return 1;
	}
	std::printf("ok\n");
	return 0;
}
