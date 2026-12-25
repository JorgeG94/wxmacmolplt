/*
 * Size-bounded partitioning of a connected weighted graph.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_partition.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "FragmenterPartition.h"

#include "FragmenterSets.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <queue>

namespace mmp {
namespace fragmenter {

namespace {

/// Cost of a state that cannot be reached.
constexpr long long kInfinite = std::numeric_limits<long long>::max() / 4;
/// Share of the bound a slab's pieces, or a plane's slice, is aimed at, leaving
/// room for stragglers.
constexpr double kFill = 0.9;
/// Above this many table updates the exact solver hands over to the greedy one.
constexpr double kTreeWorkLimit = 2.0e9;
/// Passes of moving boundary nodes after the greedy merge.
constexpr int kRefinePasses = 20;
/// Parts lighter than one in this many of the bound are absorbed.
constexpr int kSmallShare = 8;

long long EdgeCost(const SparseGraph & graph, int entry) {
	return std::llround(graph.value[entry]);
}

/// Renumbers labels, any of them non-negative, densely in the order of each one's lowest node.
Partition Relabel(std::vector<int> labels) {
	Partition result;
	result.part = std::move(labels);
	if (result.part.empty()) return result;
	std::vector<int> renamed(*std::max_element(result.part.begin(), result.part.end()) + 1, -1);
	for (int & label : result.part) {
		if (renamed[label] < 0) renamed[label] = result.count++;
		label = renamed[label];
	}
	return result;
}

/// The connected pieces of the nodes that share a label.
Partition ConnectedPieces(const SparseGraph & graph, const std::vector<int> & label) {
	const int n = graph.NodeCount();
	DisjointSets sets(n);
	for (int u = 0; u < n; ++u) {
		for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
			const int v = graph.column[p];
			if (label[v] == label[u]) sets.Merge(u, v);
		}
	}
	std::vector<int> roots(n);
	for (int u = 0; u < n; ++u) roots[u] = sets.Find(u);
	return Relabel(std::move(roots));
}

/// The dynamic programme over a tree rooted at node 0.
class TreeSolver {
public:
	TreeSolver(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight)
		: graph_(graph), bound_(maxWeight), stride_(static_cast<std::size_t>(maxWeight) + 1),
		  nodes_(graph.NodeCount()) {
		// A node heavier than the bound is given exactly the bound, so that it
		// fills a part by itself.
		for (int v = 0; v < nodes_; ++v) effective_.push_back(std::min(weight[v], bound_));
	}

	Partition Solve() {
		OrderBreadthFirst();
		Fill();
		return WalkBack();
	}

private:
	std::size_t At(int w, int v) const { return static_cast<std::size_t>(v) * stride_ + w; }

	/// Reversed, this order visits children first.
	void OrderBreadthFirst() {
		parent_.assign(nodes_, -1);
		edgeUp_.assign(nodes_, 0);
		std::vector<bool> reached(nodes_, false);
		order_.assign(1, 0);
		reached[0] = true;
		for (std::size_t head = 0; head < order_.size(); ++head) {
			const int u = order_[head];
			for (int p = graph_.rowStart[u]; p < graph_.rowStart[u + 1]; ++p) {
				const int v = graph_.column[p];
				if (reached[v]) continue;
				reached[v] = true;
				parent_[v] = u;
				edgeUp_[v] = EdgeCost(graph_, p);
				order_.push_back(v);
			}
		}
	}

	// cost_(w, v), square_(w, v): the best partition of the subtree under v in
	// which v's own part weighs w and is still open towards v's parent; the
	// square sum leaves that open part out.
	void Fill() {
		const std::size_t size = stride_ * static_cast<std::size_t>(nodes_);
		cost_.assign(size, kInfinite);
		square_.assign(size, 0);
		choice_.assign(size, 0);
		closedCost_.assign(nodes_, kInfinite);
		closedSquare_.assign(nodes_, 0);
		bestWeight_.assign(nodes_, 0);
		std::vector<int> reach(nodes_, 0);
		std::vector<long long> newCost(stride_), newSquare(stride_);

		for (auto at = order_.rbegin(); at != order_.rend(); ++at) {
			const int v = *at;
			cost_[At(effective_[v], v)] = 0;
			reach[v] = effective_[v];
			for (int p = graph_.rowStart[v]; p < graph_.rowStart[v + 1]; ++p) {
				const int u = graph_.column[p];
				if (parent_[u] != v) continue;
				std::fill(newCost.begin(), newCost.end(), kInfinite);
				std::fill(newSquare.begin(), newSquare.end(), 0);
				const int top = static_cast<int>(
					std::min<long long>(bound_, static_cast<long long>(reach[v]) + reach[u]));
				for (int w = effective_[v]; w <= top; ++w) {
					// Cut the edge to this child: its part closes at its best weight.
					if (w <= reach[v] && cost_[At(w, v)] < kInfinite) {
						newCost[w] = cost_[At(w, v)] + edgeUp_[u] + closedCost_[u];
						newSquare[w] = square_[At(w, v)] + closedSquare_[u];
						choice_[At(w, u)] = 0;
					}
					// Or keep it: the child's open part of weight wc joins this one.
					const int lowest = std::max(effective_[u], w - reach[v]);
					const int highest = std::min(reach[u], w - effective_[v]);
					for (int wc = lowest; wc <= highest; ++wc) {
						if (cost_[At(w - wc, v)] >= kInfinite || cost_[At(wc, u)] >= kInfinite) {
							continue;
						}
						const long long c = cost_[At(w - wc, v)] + cost_[At(wc, u)];
						const long long s = square_[At(w - wc, v)] + square_[At(wc, u)];
						if (c < newCost[w] || (c == newCost[w] && s < newSquare[w])) {
							newCost[w] = c;
							newSquare[w] = s;
							choice_[At(w, u)] = wc;
						}
					}
				}
				reach[v] = top;
				std::copy(newCost.begin(), newCost.end(), cost_.begin() + At(0, v));
				std::copy(newSquare.begin(), newSquare.end(), square_.begin() + At(0, v));
			}
			Close(v, reach[v]);
		}
	}

	/// The best weight for v's part if it is closed towards its parent.
	void Close(int v, int reach) {
		bestWeight_[v] = effective_[v];
		for (int w = effective_[v]; w <= reach; ++w) {
			const long long cost = cost_[At(w, v)];
			if (cost >= kInfinite) continue;
			const long long s = square_[At(w, v)] + static_cast<long long>(w) * w;
			if (cost < closedCost_[v] || (cost == closedCost_[v] && s < closedSquare_[v])) {
				closedCost_[v] = cost;
				closedSquare_[v] = s;
				bestWeight_[v] = w;
			}
		}
	}

	/// Each child was folded into its parent's table in row order, so undoing
	/// them in reverse row order recovers each decision.
	Partition WalkBack() const {
		struct Open {
			int node;
			int weight;
		};
		std::vector<int> part(nodes_, 0);
		int parts = 1;
		std::vector<Open> stack{{0, bestWeight_[0]}};
		while (!stack.empty()) {
			const int v = stack.back().node;
			int w = stack.back().weight;
			stack.pop_back();
			for (int p = graph_.rowStart[v + 1] - 1; p >= graph_.rowStart[v]; --p) {
				const int u = graph_.column[p];
				if (parent_[u] != v) continue;
				const int wc = choice_[At(w, u)];
				if (wc == 0) {
					part[u] = parts++;
					stack.push_back({u, bestWeight_[u]});
				} else {
					part[u] = part[v];
					stack.push_back({u, wc});
					w -= wc;
				}
			}
		}
		return Relabel(std::move(part));
	}

	const SparseGraph & graph_;
	const int bound_;
	const std::size_t stride_;
	const int nodes_;
	std::vector<int> effective_, order_, parent_, bestWeight_, choice_;
	std::vector<long long> edgeUp_, cost_, square_, closedCost_, closedSquare_;
};

/// The greedy merge, with the members of each part kept as linked lists.
class GreedyMerge {
public:
	GreedyMerge(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight)
		: graph_(graph), bound_(maxWeight), part_(graph.NodeCount()), partWeight_(weight),
		  version_(graph.NodeCount(), 0), next_(graph.NodeCount(), -1), last_(graph.NodeCount()),
		  joined_(graph.NodeCount(), 0) {
		std::iota(part_.begin(), part_.end(), 0);
		std::iota(last_.begin(), last_.end(), 0);
	}

	Partition Solve() {
		for (int u = 0; u < graph_.NodeCount(); ++u) PushNeighbours(u);
		while (!queue_.empty()) {
			const Candidate candidate = queue_.top();
			queue_.pop();
			const Record record = records_[candidate.record];
			const int a = record.a;
			const int b = record.b;
			// A record is stale once either part has changed since it was made.
			if (version_[a] != record.versionA || version_[b] != record.versionB) continue;
			if (static_cast<long long>(partWeight_[a]) + partWeight_[b] > bound_) continue;
			// The lower-numbered part absorbs the other.
			for (int u = b; u >= 0; u = next_[u]) part_[u] = a;
			next_[last_[a]] = b;
			last_[a] = last_[b];
			partWeight_[a] += partWeight_[b];
			partWeight_[b] = 0;
			++version_[a];
			++version_[b];
			PushNeighbours(a);
		}
		return Relabel(std::move(part_));
	}

private:
	struct Record {
		int a;
		int b;
		int versionA;
		int versionB;
	};
	struct Candidate {
		long long score;
		std::size_t record;
		/// The largest score first, and among equals the oldest.
		bool operator<(const Candidate & other) const {
			if (score != other.score) return score < other.score;
			return record > other.record;
		}
	};

	/// Queues a merge of part root with every part it shares an edge with.
	void PushNeighbours(int root) {
		touched_.clear();
		for (int member = root; member >= 0; member = next_[member]) {
			for (int p = graph_.rowStart[member]; p < graph_.rowStart[member + 1]; ++p) {
				const int other = part_[graph_.column[p]];
				if (other == root) continue;
				if (joined_[other] == 0) touched_.push_back(other);
				joined_[other] += std::max(1LL, EdgeCost(graph_, p));
			}
		}
		for (int other : touched_) {
			// At the start every pair is seen from both sides; one record is enough.
			if ((version_[root] > 0 || other > root) &&
				static_cast<long long>(partWeight_[root]) + partWeight_[other] <= bound_) {
				const int a = std::min(root, other);
				const int b = std::max(root, other);
				queue_.push(
					{(joined_[other] * 1000) / std::min(partWeight_[root], partWeight_[other]),
					 records_.size()});
				records_.push_back({a, b, version_[a], version_[b]});
			}
			joined_[other] = 0;
		}
	}

	const SparseGraph & graph_;
	const int bound_;
	std::vector<int> part_, partWeight_, version_, next_, last_;
	std::vector<long long> joined_;
	std::vector<int> touched_;
	std::vector<Record> records_;
	std::priority_queue<Candidate> queue_;
};

/// Merges the parts of a partition greedily while the bound allows.
Partition MergeParts(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight,
					 const Partition & partition) {
	std::vector<Edge> edges;
	std::vector<int> partWeight(partition.count, 0);
	for (int u = 0; u < graph.NodeCount(); ++u) {
		const int own = partition.part[u];
		partWeight[own] += weight[u];
		for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
			const int other = partition.part[graph.column[p]];
			if (other != own) edges.push_back({own, other, graph.value[p]});
		}
	}
	const Partition merged =
		PartitionGreedy(BuildSparseGraph(partition.count, edges), partWeight, maxWeight);
	std::vector<int> labels;
	for (int part : partition.part) labels.push_back(merged.part[part]);
	return Relabel(std::move(labels));
}

/// Whether the part holding node is still connected once node leaves it.
class Connectivity {
public:
	explicit Connectivity(int nodes) : seen_(nodes, 0) {}

	bool Without(const SparseGraph & graph, const std::vector<int> & part, int node, int members) {
		const int home = part[node];
		++epoch_;
		queue_.clear();
		for (int p = graph.rowStart[node]; p < graph.rowStart[node + 1]; ++p) {
			const int v = graph.column[p];
			if (part[v] == home) {
				seen_[v] = epoch_;
				queue_.push_back(v);
				break;
			}
		}
		for (std::size_t head = 0; head < queue_.size(); ++head) {
			const int u = queue_[head];
			for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
				const int v = graph.column[p];
				if (v == node || part[v] != home || seen_[v] == epoch_) continue;
				seen_[v] = epoch_;
				queue_.push_back(v);
			}
		}
		return static_cast<int>(queue_.size()) == members - 1;
	}

private:
	std::vector<int> seen_, queue_;
	int epoch_ = 0;
};

/**
 * Moves a boundary node to a neighbouring part whenever that lowers the cut,
 * the receiving part stays within the bound and the part left behind stays
 * connected and non-empty. Each move lowers the cut, so the passes terminate.
 */
void Refine(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight,
			std::vector<int> & part) {
	const int n = graph.NodeCount();
	std::vector<int> partWeight(n, 0), partCount(n, 0);
	for (int u = 0; u < n; ++u) {
		partWeight[part[u]] += weight[u];
		++partCount[part[u]];
	}
	Connectivity connectivity(n);
	// The cost of the edges from the node in hand into each part.
	std::vector<long long> toPart(n, 0);

	for (int pass = 0; pass < kRefinePasses; ++pass) {
		bool moved = false;
		for (int u = 0; u < n; ++u) {
			const int home = part[u];
			if (partCount[home] < 2) continue;
			for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
				toPart[part[graph.column[p]]] += EdgeCost(graph, p);
			}
			int best = -1;
			long long toBest = toPart[home];
			for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
				const int target = part[graph.column[p]];
				if (target == home) continue;
				if (static_cast<long long>(partWeight[target]) + weight[u] > maxWeight) continue;
				if (toPart[target] > toBest) {
					toBest = toPart[target];
					best = target;
				}
			}
			for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
				toPart[part[graph.column[p]]] = 0;
			}
			if (best < 0) continue;
			if (!connectivity.Without(graph, part, u, partCount[home])) continue;
			part[u] = best;
			partWeight[home] -= weight[u];
			partWeight[best] += weight[u];
			--partCount[home];
			++partCount[best];
			moved = true;
		}
		if (!moved) break;
	}
}

/// Unit vector along the largest spread of the points about their centre.
Vec3 LongestAxis(const std::vector<int> & weight, const std::vector<Vec3> & position,
				 const std::vector<int> & nodes, const Vec3 & centre) {
	constexpr int kIterations = 200;
	double covariance[3][3] = {};
	for (int node : nodes) {
		const Vec3 d = Difference(position[node], centre);
		const double w = static_cast<double>(weight[node]);
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) covariance[i][j] += (w * d[j]) * d[i];
		}
	}
	// Power iteration, started along the coordinate axis of largest variance so
	// the start is never orthogonal to the answer.
	int largest = 0;
	for (int i = 1; i < 3; ++i) {
		if (covariance[i][i] > covariance[largest][largest]) largest = i;
	}
	Vec3 axis{0.0, 0.0, 0.0};
	axis[largest] = 1.0;
	for (int k = 0; k < kIterations; ++k) {
		Vec3 product{0.0, 0.0, 0.0};
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) product[i] += covariance[i][j] * axis[j];
		}
		const double length = Norm(product);
		if (length <= std::numeric_limits<double>::min()) return {1.0, 0.0, 0.0};
		for (int i = 0; i < 3; ++i) axis[i] = product[i] / length;
	}
	return axis;
}

/// Each listed node's position along the axis the nodes spread along most.
std::vector<double> AlongLongestAxis(const std::vector<int> & weight,
									 const std::vector<Vec3> & position,
									 const std::vector<int> & nodes) {
	Vec3 centre{0.0, 0.0, 0.0};
	long long total = 0;
	for (int node : nodes) {
		for (int c = 0; c < 3; ++c) {
			centre[c] += position[node][c] * static_cast<double>(weight[node]);
		}
		total += weight[node];
	}
	for (double & c : centre) c /= static_cast<double>(total);
	const Vec3 axis = LongestAxis(weight, position, nodes, centre);
	std::vector<double> along;
	along.reserve(nodes.size());
	for (int node : nodes) along.push_back(Dot(Difference(position[node], centre), axis));
	return along;
}

/// The positions of the values in ascending order, equal ones as they stood.
std::vector<int> SortedOrder(const std::vector<double> & values) {
	std::vector<int> order(values.size());
	std::iota(order.begin(), order.end(), 0);
	std::stable_sort(order.begin(), order.end(),
					 [&values](int a, int b) { return values[a] < values[b]; });
	return order;
}

/**
 * Each node's distance, measured along the edges, from one end of the graph.
 * The end is every node within kEndDepth of the lowest value of along, so the
 * distance grows from a flat face rather than a point and its levels follow
 * the graph around a bend.
 */
std::vector<double> GeodesicCoordinate(const SparseGraph & graph,
									   const std::vector<Vec3> & position,
									   const std::vector<double> & along) {
	constexpr double kEndDepth = 3.0; // thickness of the starting face, in Angstrom
	// One extra node, joined at no cost to the whole starting face, turns a
	// search from many sources into a search from one.
	const int n = graph.NodeCount();
	const double lowest = *std::min_element(along.begin(), along.end());
	std::vector<Edge> edges;
	for (int u = 0; u < n; ++u) {
		for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
			const int v = graph.column[p];
			edges.push_back({u, v, Norm(Difference(position[u], position[v]))});
		}
		if (along[u] <= lowest + kEndDepth) {
			edges.push_back({u, n, 0.0});
			edges.push_back({n, u, 0.0});
		}
	}
	std::vector<double> distance = ShortestDistances(BuildSparseGraph(n + 1, edges), n);
	distance.resize(n);
	return distance;
}

/// Labels piece as one part, or divides it in two along its longest axis and splits each.
class PlaneSplitter {
public:
	PlaneSplitter(const std::vector<int> & weight, const std::vector<Vec3> & position,
				  int maxWeight)
		: weight_(weight), position_(position), bound_(static_cast<double>(maxWeight)),
		  part_(weight.size(), 0) {}

	std::vector<int> Run() && {
		std::vector<int> all(weight_.size());
		std::iota(all.begin(), all.end(), 0);
		Split(all);
		return std::move(part_);
	}

private:
	void Split(const std::vector<int> & piece) {
		const int m = static_cast<int>(piece.size());
		long long sum = 0;
		for (int node : piece) sum += weight_[node];
		const double total = static_cast<double>(sum);
		if (total <= bound_ || m == 1) {
			for (int node : piece) part_[node] = count_;
			++count_;
			return;
		}
		const std::vector<int> order = SortedOrder(AlongLongestAxis(weight_, position_, piece));

		// As many shares as the bound asks for, the lower half of them on this side.
		const int shares = std::max(2, static_cast<int>(std::ceil(total / (kFill * bound_))));
		const double target = total * static_cast<double>(shares / 2) / static_cast<double>(shares);
		double running = 0.0;
		int cut = m - 1;
		for (int k = 0; k < m - 1; ++k) {
			running += static_cast<double>(weight_[piece[order[k]]]);
			if (running >= target) {
				cut = k + 1;
				break;
			}
		}
		std::vector<int> lower, upper;
		for (int k = 0; k < m; ++k) (k < cut ? lower : upper).push_back(piece[order[k]]);
		Split(lower);
		Split(upper);
	}

	const std::vector<int> & weight_;
	const std::vector<Vec3> & position_;
	const double bound_;
	std::vector<int> part_;
	int count_ = 0;
};

} // namespace

Partition PartitionTree(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight) {
	return TreeSolver(graph, weight, maxWeight).Solve();
}

Partition PartitionGreedy(const SparseGraph & graph, const std::vector<int> & weight,
						  int maxWeight) {
	return GreedyMerge(graph, weight, maxWeight).Solve();
}

Partition PartitionInertial(const SparseGraph & graph, const std::vector<int> & weight,
							const std::vector<Vec3> & position, int maxWeight) {
	// A plane can leave a share in several pieces; each piece is a part.
	const Partition pieces =
		ConnectedPieces(graph, PlaneSplitter(weight, position, maxWeight).Run());
	return MergeParts(graph, weight, maxWeight, pieces);
}

std::optional<Partition> PartitionSlabs(const SparseGraph & graph, const std::vector<int> & weight,
										const std::vector<double> & coordinate, int maxWeight) {
	const int n = graph.NodeCount();
	// Slabs are filled short of the bound, so a part has room to take up the
	// stragglers its boundaries leave.
	const int slabBound = std::max(1, static_cast<int>(kFill * static_cast<double>(maxWeight)));
	const std::vector<int> order = SortedOrder(coordinate);
	std::vector<int> rank(n);
	for (int k = 0; k < n; ++k) rank[order[k]] = k;

	// crossing[k]: cost of the edges from the first k nodes to the rest.
	std::vector<long long> crossing(n + 1, 0);
	for (int u = 0; u < n; ++u) {
		for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
			const int v = graph.column[p];
			if (rank[v] <= rank[u]) continue;
			crossing[rank[u] + 1] += EdgeCost(graph, p);
			crossing[rank[v] + 1] -= EdgeCost(graph, p);
		}
	}
	for (int k = 1; k <= n; ++k) crossing[k] += crossing[k - 1];

	// best[j]: cheapest way to end a slab after the first j nodes;
	// slabStart[j] is the rank of the first node of that slab.
	std::vector<long long> best(n + 1, kInfinite);
	std::vector<int> slabStart(n + 1, 0), parent(n), pieceWeight(n);
	auto find = [&parent](int node) {
		while (parent[node] != node) {
			parent[node] = parent[parent[node]];
			node = parent[node];
		}
		return node;
	};
	best[0] = 0;
	for (int i = 0; i < n; ++i) {
		if (best[i] >= kInfinite) continue;
		bool fits = true;
		for (int j = i + 1; j <= n; ++j) {
			// Add the node of rank j - 1 to the slab begun at rank i.
			const int u = order[j - 1];
			parent[u] = u;
			pieceWeight[u] = weight[u];
			for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
				const int v = graph.column[p];
				if (rank[v] < i || rank[v] >= j - 1) continue;
				const int ru = find(u);
				const int rv = find(v);
				if (ru == rv) continue;
				parent[ru] = rv;
				pieceWeight[rv] += pieceWeight[ru];
				if (pieceWeight[rv] > slabBound) fits = false;
			}
			// A lone node above the bound may still stand as a slab by itself.
			if (!fits || (weight[u] > slabBound && j > i + 1)) break;
			if (best[i] + crossing[j] < best[j]) {
				best[j] = best[i] + crossing[j];
				slabStart[j] = i;
			}
			if (weight[u] > slabBound) break;
		}
	}
	if (best[n] >= kInfinite) return std::nullopt;

	std::vector<int> slabOf(n);
	for (int j = n; j > 0; j = slabStart[j]) {
		for (int k = slabStart[j]; k < j; ++k) slabOf[order[k]] = j;
	}
	Partition partition = ConnectedPieces(graph, slabOf);
	AbsorbSmall(graph, weight, maxWeight, partition);
	return partition;
}

void AbsorbSmall(const SparseGraph & graph, const std::vector<int> & weight, int maxWeight,
				 Partition & partition) {
	std::vector<std::vector<int>> members(partition.count);
	std::vector<long long> partWeight(partition.count, 0), joined(partition.count, 0);
	for (int u = 0; u < graph.NodeCount(); ++u) {
		members[partition.part[u]].push_back(u);
		partWeight[partition.part[u]] += weight[u];
	}
	std::vector<int> touched;
	bool changed = true;
	while (changed) {
		changed = false;
		for (int a = 0; a < partition.count; ++a) {
			if (partWeight[a] == 0 || partWeight[a] * kSmallShare >= maxWeight) continue;
			touched.clear();
			for (int u : members[a]) {
				for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
					const int b = partition.part[graph.column[p]];
					if (b == a) continue;
					if (joined[b] == 0) touched.push_back(b);
					joined[b] += EdgeCost(graph, p);
				}
			}
			// The most strongly joined that has room, the lowest of equals.
			int target = -1;
			for (int b : touched) {
				if (joined[b] == 0 || partWeight[a] + partWeight[b] > maxWeight) continue;
				if (target < 0 || joined[b] > joined[target] ||
					(joined[b] == joined[target] && b < target)) {
					target = b;
				}
			}
			for (int b : touched) joined[b] = 0;
			if (target < 0) continue;
			for (int u : members[a]) partition.part[u] = target;
			members[target].insert(members[target].end(), members[a].begin(), members[a].end());
			members[a].clear();
			partWeight[target] += partWeight[a];
			partWeight[a] = 0;
			changed = true;
		}
	}
	partition = Relabel(std::move(partition.part));
}

long long CutCost(const SparseGraph & graph, const std::vector<int> & part) {
	long long cost = 0;
	for (int u = 0; u < graph.NodeCount(); ++u) {
		for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
			const int v = graph.column[p];
			if (v > u && part[v] != part[u]) cost += EdgeCost(graph, p);
		}
	}
	return cost;
}

int AdjacentPairs(const SparseGraph & graph, const std::vector<int> & part) {
	std::vector<std::pair<int, int>> pairs;
	for (int u = 0; u < graph.NodeCount(); ++u) {
		for (int p = graph.rowStart[u]; p < graph.rowStart[u + 1]; ++p) {
			const int b = part[graph.column[p]];
			// Each pair is counted from its lower-numbered part.
			if (b > part[u]) pairs.emplace_back(part[u], b);
		}
	}
	std::sort(pairs.begin(), pairs.end());
	return static_cast<int>(std::unique(pairs.begin(), pairs.end()) - pairs.begin());
}

BestPartition PartitionGraph(const SparseGraph & graph, const std::vector<int> & weight,
							 int maxWeight, const std::vector<Vec3> * position) {
	const int n = graph.NodeCount();
	const long long total = std::accumulate(weight.begin(), weight.end(), 0LL);
	const double work = static_cast<double>(n) * static_cast<double>(maxWeight) *
						static_cast<double>(std::min<long long>(maxWeight, total));
	BestPartition best;
	best.exact = graph.EntryCount() == 2 * (n - 1) && work <= kTreeWorkLimit;
	if (best.exact) {
		best.partition = PartitionTree(graph, weight, maxWeight);
		return best;
	}

	std::vector<int> part = PartitionGreedy(graph, weight, maxWeight).part;
	Refine(graph, weight, maxWeight, part);
	best.partition = Relabel(std::move(part));
	if (position == nullptr) return best;

	// With coordinates, geometric partitions compete with the greedy one. The
	// winner is the one with the fewest pairs of parts joined by an edge, and
	// among equals the one that cuts least. On a silica particle the error of a
	// capped two-body expansion rose with that count across six partitions, and
	// did not follow the number of bonds cut.
	auto keepBetter = [&graph, &best](Partition candidate) {
		const int pairsNow = AdjacentPairs(graph, best.partition.part);
		const int pairsNew = AdjacentPairs(graph, candidate.part);
		if (pairsNew < pairsNow ||
			(pairsNew == pairsNow &&
			 CutCost(graph, candidate.part) < CutCost(graph, best.partition.part))) {
			best.partition = std::move(candidate);
		}
	};
	std::vector<int> all(n);
	std::iota(all.begin(), all.end(), 0);
	std::vector<double> along = AlongLongestAxis(weight, *position, all);
	if (auto slabs = PartitionSlabs(graph, weight, along, maxWeight)) keepBetter(std::move(*slabs));
	// The same slicing, by distance along the edges from one end: it follows a
	// bent or closed shape that a straight axis cuts across.
	along = GeodesicCoordinate(graph, *position, along);
	if (auto slabs = PartitionSlabs(graph, weight, along, maxWeight)) keepBetter(std::move(*slabs));
	keepBetter(PartitionInertial(graph, weight, *position, maxWeight));
	return best;
}

} // namespace fragmenter
} // namespace mmp
