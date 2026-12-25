/*
 * The covalent bond graph, from covalent radii.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_bonding.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "FragmenterBonds.h"

#include "Fragmenter.h"
#include "FragmenterElements.h"
#include "FragmenterSpatial.h"

#include <algorithm>
#include <cstddef>
#include <string>
#include <utility>

namespace mmp {
namespace fragmenter {

namespace {

/// Two atoms with a common neighbour are bonded only within this multiple of their summed radii.
constexpr double kAngleScale = 1.15;

/**
 * Unmarks a stretched bond between two atoms that share a bonded neighbour.
 *
 * Two atoms bonded to a third can come within the bonding distance of each
 * other without being bonded: the bridgeheads of bicyclo[1.1.1]pentane, the
 * phosphorus atoms of a pyrophosphate. A real three-membered ring has bonds
 * near the sum of the radii, so only a pair beyond kAngleScale times that sum
 * is dropped.
 */
void DropLongBondsAcrossAnAngle(const std::vector<int> & elements,
								const std::vector<NeighbourPair> & pairs,
								std::vector<bool> & keep) {
	std::vector<std::vector<int>> neighbours(elements.size());
	for (std::size_t k = 0; k < pairs.size(); ++k) {
		if (!keep[k]) continue;
		neighbours[pairs[k].first].push_back(pairs[k].second);
		neighbours[pairs[k].second].push_back(pairs[k].first);
	}
	// Decided for every pair against the same bonds, then applied at once, so
	// the outcome does not depend on the order of the pairs.
	std::vector<bool> drop(pairs.size(), false);
	for (std::size_t k = 0; k < pairs.size(); ++k) {
		if (!keep[k]) continue;
		const int i = pairs[k].first;
		const int j = pairs[k].second;
		const double radii = CovalentRadius(elements[i]) + CovalentRadius(elements[j]);
		if (pairs[k].distance <= kAngleScale * radii) continue;
		for (int a : neighbours[i]) {
			if (std::find(neighbours[j].begin(), neighbours[j].end(), a) != neighbours[j].end()) {
				drop[k] = true;
				break;
			}
		}
	}
	for (std::size_t k = 0; k < pairs.size(); ++k) {
		if (drop[k]) keep[k] = false;
	}
}

/// Connected components, numbered by each one's lowest atom.
void LabelMolecules(BondGraph & graph) {
	const int n = graph.AtomCount();
	std::fill(graph.molecule.begin(), graph.molecule.end(), -1);
	std::vector<int> queue;
	graph.moleculeCount = 0;
	for (int seed = 0; seed < n; ++seed) {
		if (graph.molecule[seed] >= 0) continue;
		graph.molecule[seed] = graph.moleculeCount;
		queue.assign(1, seed);
		for (std::size_t head = 0; head < queue.size(); ++head) {
			for (const Neighbour & next : graph.Neighbours(queue[head])) {
				if (graph.molecule[next.atom] >= 0) continue;
				graph.molecule[next.atom] = graph.moleculeCount;
				queue.push_back(next.atom);
			}
		}
		++graph.moleculeCount;
	}
}

} // namespace

BondGraph MakeBondGraph(int atoms, std::vector<std::array<int, 2>> bonds) {
	BondGraph graph;
	graph.bonds = std::move(bonds);
	graph.molecule.resize(atoms);
	graph.start.assign(atoms + 1, 0);
	for (const auto & bond : graph.bonds) {
		++graph.start[bond[0] + 1];
		++graph.start[bond[1] + 1];
	}
	for (int a = 0; a < atoms; ++a) graph.start[a + 1] += graph.start[a];
	// The bonds ascend, so each atom's neighbours come out ascending too.
	graph.adjacency.resize(2 * graph.bonds.size());
	std::vector<int> fill(graph.start.begin(), graph.start.end() - 1);
	for (int b = 0; b < graph.BondCount(); ++b) {
		const int i = graph.bonds[b][0];
		const int j = graph.bonds[b][1];
		graph.adjacency[fill[i]++] = {j, b};
		graph.adjacency[fill[j]++] = {i, b};
	}
	LabelMolecules(graph);
	return graph;
}

BondGraph BuildBondGraph(const std::vector<int> & elements, const std::vector<Vec3> & positions,
						 double bondScale) {
	const int n = static_cast<int>(elements.size());
	double maxRadius = 0.0;
	for (int z : elements) maxRadius = std::max(maxRadius, CovalentRadius(z));

	const std::vector<NeighbourPair> pairs = NeighbourPairs(positions, 2.0 * bondScale * maxRadius);
	const auto closest = std::min_element(
		pairs.begin(), pairs.end(),
		[](const NeighbourPair & a, const NeighbourPair & b) { return a.distance < b.distance; });
	if (closest != pairs.end() && closest->distance < kMinSeparation) {
		throw FragmenterError(FragmenterRefusal::CoincidentAtoms,
							  "Atoms " + ElementSymbol(elements[closest->first]) +
								  std::to_string(closest->first + 1) + " and " +
								  ElementSymbol(elements[closest->second]) +
								  std::to_string(closest->second + 1) + " are at the same place.");
	}

	std::vector<bool> keep(pairs.size());
	for (std::size_t k = 0; k < pairs.size(); ++k) {
		const int zi = elements[pairs[k].first];
		const int zj = elements[pairs[k].second];
		double limit = CovalentRadius(zi) + CovalentRadius(zj);
		if (!(IsMetal(zi) && IsMetal(zj))) limit = bondScale * limit;
		keep[k] = pairs[k].distance < limit && !(IsIonicMetal(zi) || IsIonicMetal(zj));
	}
	DropLongBondsAcrossAnAngle(elements, pairs, keep);

	std::vector<std::array<int, 2>> bonds;
	std::vector<double> lengths;
	for (std::size_t k = 0; k < pairs.size(); ++k) {
		if (!keep[k]) continue;
		bonds.push_back({pairs[k].first, pairs[k].second});
		lengths.push_back(pairs[k].distance);
	}
	BondGraph graph = MakeBondGraph(n, std::move(bonds));
	graph.lengths = std::move(lengths);
	return graph;
}

std::vector<bool> RingBonds(const BondGraph & graph) {
	const int n = graph.AtomCount();
	std::vector<bool> inRing(graph.BondCount(), true);
	std::vector<int> found(n, 0), low(n), via(n), next(n), stack;
	int clock = 0;
	auto visit = [&](int atom, int bond) {
		via[atom] = bond;
		next[atom] = graph.start[atom];
		found[atom] = low[atom] = ++clock;
		stack.push_back(atom);
	};
	for (int root = 0; root < n; ++root) {
		if (found[root] != 0) continue;
		visit(root, -1);
		while (!stack.empty()) {
			const int u = stack.back();
			if (next[u] < graph.start[u + 1]) {
				const Neighbour step = graph.adjacency[next[u]++];
				// Not back along the bond this atom was reached by.
				if (step.bond == via[u]) continue;
				if (found[step.atom] != 0) {
					low[u] = std::min(low[u], found[step.atom]);
				} else {
					visit(step.atom, step.bond);
				}
			} else {
				// Done with u: if nothing below it reaches above it, the bond
				// it was reached by is a bridge.
				stack.pop_back();
				if (via[u] < 0) continue;
				if (low[u] > found[stack.back()]) inRing[via[u]] = false;
				low[stack.back()] = std::min(low[stack.back()], low[u]);
			}
		}
	}
	return inRing;
}

} // namespace fragmenter
} // namespace mmp
