/*
 * Size-bounded partitioning of a connected weighted graph into connected parts
 * no heavier than a bound, cutting as little edge cost as possible. A tree is
 * solved exactly; a graph with cycles by heuristics. Costs are whole numbers
 * throughout, so equal inputs give equal partitions. Nothing here knows about
 * chemistry.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_partition.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_PARTITION_H
#define MMP_FRAGMENTER_PARTITION_H

#include "FragmenterGraph.h"
#include "FragmenterMath.h"

#include <optional>
#include <vector>

namespace mmp {
namespace fragmenter {

// In all of these the graph is symmetric and the value of an entry is the cost
// of cutting that edge.

struct Partition {
	std::vector<int> part; ///< of each node, from 0, numbered by each part's lowest node
	int count = 0;
};

/**
 * The cheapest partition of a tree into connected parts within the bound, by
 * dynamic programming; among equally cheap ones the most even. A node heavier
 * than the bound stands alone.
 */
Partition PartitionTree(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight);

/**
 * Merges parts while the bound allows, scoring two parts by the cost of the
 * edges between them over the weight of the lighter one, so a small part is
 * absorbed before two large ones are joined. Equal scores are taken in the
 * order they arose.
 */
Partition PartitionGreedy(const SparseGraph & graph, const std::vector<int> & weight,
						  int maxWeight);

/**
 * Cuts each piece too heavy across its longest axis, and merges greedily
 * afterwards. On a rod or a ring that gives cross-section slices, each
 * touching only the slice before and after.
 */
Partition PartitionInertial(const SparseGraph & graph, const std::vector<int> & weight,
							const std::vector<Vec3> & position, int maxWeight);

/**
 * Slices into slabs along one coordinate, the boundaries where the edges
 * crossing them cost least; the parts are the connected pieces of each slab.
 * Empty when no slab, however thin, keeps every piece within the bound.
 */
std::optional<Partition> PartitionSlabs(const SparseGraph & graph, const std::vector<int> & weight,
										const std::vector<double> & coordinate, int maxWeight);

/**
 * Merges each part lighter than an eighth of the bound into the neighbour it
 * shares the most edge cost with, where the bound allows.
 */
void AbsorbSmall(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight,
				 Partition & partition);

/// Total cost of the edges whose ends lie in different parts.
long long CutCost(const SparseGraph & graph, const std::vector<int> & part);

/// Number of pairs of parts that share at least one edge; part labels start at 0.
int AdjacentPairs(const SparseGraph & graph, const std::vector<int> & part);

struct BestPartition {
	Partition partition;
	bool exact = false; ///< the cut is provably the cheapest
};

/// Exact for a tree of manageable size. Positions, one per node, let a graph
/// with cycles also be sliced by planes; position may be null.
BestPartition PartitionGraph(const SparseGraph & graph, const std::vector<int> & weight,
							 int maxWeight, const std::vector<Vec3> * position);

} // namespace fragmenter
} // namespace mmp

#endif
