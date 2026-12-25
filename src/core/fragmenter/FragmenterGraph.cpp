/*
 * A sparse weighted graph and shortest paths on it.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (pic v0.9.2: pic_csr, pic_graph).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "FragmenterGraph.h"

#include <algorithm>
#include <functional>
#include <limits>
#include <queue>
#include <utility>

namespace mmp {
namespace fragmenter {

SparseGraph BuildSparseGraph(int nodes, const std::vector<Edge> & edges) {
	// Bucket by row keeping the order given, then a stable sort by column.
	std::vector<int> start(nodes + 1, 0);
	for (const Edge & edge : edges) ++start[edge.from + 1];
	for (int u = 0; u < nodes; ++u) start[u + 1] += start[u];
	std::vector<std::pair<int, double>> entries(edges.size());
	std::vector<int> fill(start.begin(), start.end() - 1);
	for (const Edge & edge : edges) entries[fill[edge.from]++] = {edge.to, edge.value};

	SparseGraph graph;
	graph.rowStart.reserve(nodes + 1);
	graph.column.reserve(edges.size());
	graph.value.reserve(edges.size());
	for (int u = 0; u < nodes; ++u) {
		std::stable_sort(entries.begin() + start[u], entries.begin() + start[u + 1],
						 [](const auto & a, const auto & b) { return a.first < b.first; });
		for (int k = start[u]; k < start[u + 1]; ++k) {
			if (k > start[u] && entries[k].first == graph.column.back()) {
				graph.value.back() += entries[k].second;
			} else {
				graph.column.push_back(entries[k].first);
				graph.value.push_back(entries[k].second);
			}
		}
		graph.rowStart.push_back(static_cast<int>(graph.column.size()));
	}
	return graph;
}

std::vector<double> ShortestDistances(const SparseGraph & graph, int source) {
	std::vector<double> distance(graph.NodeCount(), std::numeric_limits<double>::max());
	std::vector<bool> settled(graph.NodeCount(), false);
	// The order among equal distances cannot change a distance, so the queue
	// needs no tie rule of its own.
	using Entry = std::pair<double, int>;
	std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
	distance[source] = 0.0;
	queue.push({0.0, source});
	while (!queue.empty()) {
		const int u = queue.top().second;
		queue.pop();
		if (settled[u]) continue;
		settled[u] = true;
		for (int k = graph.rowStart[u]; k < graph.rowStart[u + 1]; ++k) {
			const int v = graph.column[k];
			const double candidate = distance[u] + graph.value[k];
			if (candidate < distance[v]) {
				distance[v] = candidate;
				queue.push({candidate, v});
			}
		}
	}
	return distance;
}

} // namespace fragmenter
} // namespace mmp
