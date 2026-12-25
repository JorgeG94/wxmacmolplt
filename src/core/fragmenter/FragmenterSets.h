/*
 * Disjoint-set forest (union-find). Nothing here knows about chemistry.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_disjoint_set.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_SETS_H
#define MMP_FRAGMENTER_SETS_H

#include <algorithm>
#include <numeric>
#include <vector>

namespace mmp {
namespace fragmenter {

/// A partition of 0..n-1 into sets, each named by its smallest element, so the
/// names do not depend on the order of the merges.
class DisjointSets {
public:
	explicit DisjointSets(int n) : parent_(n) { std::iota(parent_.begin(), parent_.end(), 0); }

	/// The smallest element of the set holding i.
	int Find(int i) {
		int root = i;
		while (parent_[root] != root) root = parent_[root];
		while (parent_[i] != root) {
			const int up = parent_[i];
			parent_[i] = root;
			i = up;
		}
		return root;
	}

	void Merge(int i, int j) {
		const int a = Find(i);
		const int b = Find(j);
		if (a != b) parent_[std::max(a, b)] = std::min(a, b);
	}

	/// Dense labels from 0, numbered by each set's smallest element.
	std::vector<int> Labels(int & count) {
		std::vector<int> labels(parent_.size());
		count = 0;
		for (int i = 0; i < static_cast<int>(parent_.size()); ++i) {
			const int root = Find(i);
			// root < i unless i is one, so it is already labelled.
			labels[i] = root == i ? count++ : labels[root];
		}
		return labels;
	}

private:
	std::vector<int> parent_;
};

} // namespace fragmenter
} // namespace mmp

#endif
