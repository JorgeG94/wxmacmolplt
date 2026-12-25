/*
 * A sparse weighted graph and shortest paths on it, with pic's ordering of
 * entries and summing of repeated ones, which partitions turn on.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (pic v0.9.2: pic_csr, pic_graph).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_GRAPH_H
#define MMP_FRAGMENTER_GRAPH_H

#include <vector>

namespace mmp {
namespace fragmenter {

struct Edge {
	int from;
	int to;
	double value;
};

/// Compressed sparse rows: the entries of row u are [rowStart[u], rowStart[u + 1]),
/// their columns ascending and without repeats.
struct SparseGraph {
	std::vector<int> rowStart{0};
	std::vector<int> column;
	std::vector<double> value;

	int NodeCount() const { return static_cast<int>(rowStart.size()) - 1; }
	int EntryCount() const { return static_cast<int>(column.size()); }
};

/// Entries of the same row and column are summed, in the order given.
SparseGraph BuildSparseGraph(int nodes, const std::vector<Edge> & edges);

/// Distance from source to every node; values must not be negative. A node not
/// reached has the largest double.
std::vector<double> ShortestDistances(const SparseGraph & graph, int source);

} // namespace fragmenter
} // namespace mmp

#endif
