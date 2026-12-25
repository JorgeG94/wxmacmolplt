/*
 * Keeping atoms from carrying more than one cut bond.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_fragmenter.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "FragmenterRepair.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <numeric>

namespace mmp {
namespace fragmenter {

namespace {

constexpr int kMaxPasses = 50;
/// Passes a unit just moved is held still for.
constexpr int kTabuPasses = 5;

class CutRepair {
public:
	CutRepair(const BondGraph & graph, const std::vector<int> & unitOf, std::vector<int> & fragment,
			  bool apart)
		: graph_(graph), unitOf_(unitOf), fragment_(fragment), apart_(apart),
		  stamp_(graph.AtomCount(), 0), seen_(graph.AtomCount(), 0) {
		const int units = *std::max_element(unitOf.begin(), unitOf.end()) + 1;
		members_.resize(units);
		for (int x = 0; x < graph.AtomCount(); ++x) members_[unitOf[x]].push_back(x);
		size_.assign(*std::max_element(fragment.begin(), fragment.end()) + 1, 0);
		for (int f : fragment) ++size_[f];
		lastMoved_.assign(units, -kTabuPasses);
	}

	RepairResult Run(int maxAtoms) {
		// Three stages. Moves that help, within the bound. Then moves that
		// help, letting a fragment outgrow the bound: colliding caps break the
		// calculation, a few atoms too many only slow it. Then moves that
		// merely shift the problem to a neighbour, from where it can often be
		// resolved; a unit just moved is held still for a while so these cannot
		// cycle, and the best arrangement seen is the one kept.
		const std::vector<int> original = fragment_;
		std::vector<int> best = fragment_;
		int bestTotal = TotalExcess();
		for (int stage = 1; stage <= 3; ++stage) {
			bound_ = stage == 1 ? maxAtoms : std::numeric_limits<int>::max() - graph_.AtomCount();
			for (int pass = 0; pass < kMaxPasses; ++pass) {
				++clock_;
				moves_ = 0;
				for (int x = 0; x < graph_.AtomCount(); ++x) {
					if (Excess(x) == 0) continue;
					Improve(x, stage == 3 ? 0 : 1);
				}
				const int total = TotalExcess();
				if (total < bestTotal) {
					bestTotal = total;
					best = fragment_;
				}
				if (moves_ == 0 || bestTotal == 0) break;
			}
			if (bestTotal == 0) break;
		}
		fragment_ = best;
		RepairResult result;
		for (int x = 0; x < graph_.AtomCount(); ++x) {
			if (Excess(x) > 0) ++result.atomsLeft;
			if (fragment_[x] != original[x]) ++result.atomsMoved;
		}
		return result;
	}

private:
	/// Bonds of atom that lead out of its fragment.
	int CutsOf(int atom) const {
		int cuts = 0;
		for (const Neighbour & n : graph_.Neighbours(atom)) {
			if (fragment_[n.atom] != fragment_[atom]) ++cuts;
		}
		return cuts;
	}

	/// How far atom breaks the rules: cut bonds beyond one, and, where cuts
	/// must be apart, each neighbour in its own fragment that also carries a cut.
	int Excess(int atom) const {
		const int own = CutsOf(atom);
		int excess = std::max(own - 1, 0);
		if (!apart_ || own == 0) return excess;
		for (const Neighbour & n : graph_.Neighbours(atom)) {
			if (fragment_[n.atom] != fragment_[atom]) continue;
			if (CutsOf(n.atom) > 0) ++excess;
		}
		return excess;
	}

	int TotalExcess() const {
		int total = 0;
		for (int atom = 0; atom < graph_.AtomCount(); ++atom) total += Excess(atom);
		return total;
	}

	/// Makes the best allowed move around atom x, if one gains at least leastGain.
	void Improve(int x, int leastGain) {
		int bestGain = leastGain - 1;
		int bestUnit = -1;
		int bestTo = -1;
		for (const Neighbour & n : graph_.Neighbours(x)) {
			const int y = n.atom;
			if (fragment_[y] == fragment_[x]) continue;
			for (int trial = 0; trial < 2; ++trial) {
				// Either the severed neighbour's unit comes over, or this
				// atom's unit goes to it.
				const int unit = trial == 0 ? unitOf_[y] : unitOf_[x];
				const int destination = trial == 0 ? fragment_[x] : fragment_[y];
				if (clock_ - lastMoved_[unit] < kTabuPasses) continue;
				if (!MayMove(unit, destination)) continue;
				const int gain = GainOfMove(unit, destination);
				if (gain > bestGain) {
					bestGain = gain;
					bestUnit = unit;
					bestTo = destination;
				}
			}
		}
		if (bestUnit < 0) return;
		Move(bestUnit, bestTo);
		lastMoved_[bestUnit] = clock_;
		++moves_;
	}

	int SizeOfUnit(int unit) const { return static_cast<int>(members_[unit].size()); }

	/// Whether unit fits in destination and leaves its own fragment in one piece.
	bool MayMove(int unit, int destination) {
		if (static_cast<long long>(size_[destination]) + SizeOfUnit(unit) > bound_) return false;
		return StaysConnected(unit, fragment_[members_[unit].front()]);
	}

	/// Summed excess over every atom a move of unit can change: its atoms and
	/// their neighbours, and one bond further where cuts must be apart.
	int LocalExcess(int unit) {
		++stampClock_;
		int total = 0;
		auto count = [this, &total](int atom) {
			if (stamp_[atom] == stampClock_) return;
			stamp_[atom] = stampClock_;
			total += Excess(atom);
		};
		for (int atom : members_[unit]) {
			count(atom);
			for (const Neighbour & n : graph_.Neighbours(atom)) {
				count(n.atom);
				if (!apart_) continue;
				for (const Neighbour & m : graph_.Neighbours(n.atom)) count(m.atom);
			}
		}
		return total;
	}

	/// How far moving unit lowers the excess; negative if it raises it.
	int GainOfMove(int unit, int destination) {
		const int source = fragment_[members_[unit].front()];
		const int before = LocalExcess(unit);
		Move(unit, destination);
		const int gain = before - LocalExcess(unit);
		Move(unit, source);
		return gain;
	}

	void Move(int unit, int destination) {
		const int source = fragment_[members_[unit].front()];
		for (int atom : members_[unit]) fragment_[atom] = destination;
		size_[source] -= SizeOfUnit(unit);
		size_[destination] += SizeOfUnit(unit);
	}

	/// Whether what is left of fragment home without unit is in one piece;
	/// nothing left counts.
	bool StaysConnected(int unit, int home) {
		const int rest = size_[home] - SizeOfUnit(unit);
		// A fragment the unit was all of simply ceases to exist.
		if (rest < 1) return true;
		++seenClock_;
		queue_.clear();
		// Any atom of the fragment next to the unit is a place to start from.
		Seed(unit, home);
		for (std::size_t head = 0; head < queue_.size(); ++head) {
			for (const Neighbour & n : graph_.Neighbours(queue_[head])) {
				if (seen_[n.atom] == seenClock_ || fragment_[n.atom] != home ||
					unitOf_[n.atom] == unit) {
					continue;
				}
				seen_[n.atom] = seenClock_;
				queue_.push_back(n.atom);
			}
		}
		return static_cast<int>(queue_.size()) == rest;
	}

	void Seed(int unit, int home) {
		for (int atom : members_[unit]) {
			for (const Neighbour & n : graph_.Neighbours(atom)) {
				if (fragment_[n.atom] == home && unitOf_[n.atom] != unit) {
					seen_[n.atom] = seenClock_;
					queue_.push_back(n.atom);
					return;
				}
			}
		}
	}

	const BondGraph & graph_;
	const std::vector<int> & unitOf_;
	std::vector<int> & fragment_;
	const bool apart_;
	std::vector<std::vector<int>> members_; ///< atoms of each unit
	std::vector<int> size_;                 ///< atoms in each fragment
	std::vector<int> lastMoved_, stamp_, seen_, queue_;
	int stampClock_ = 0;
	int seenClock_ = 0;
	int clock_ = 0;
	int bound_ = 0;
	int moves_ = 0;
};

} // namespace

RepairResult LimitCutsPerAtom(const BondGraph & graph, const std::vector<int> & unitOf,
							  int maxAtoms, std::vector<int> & fragment, bool apart) {
	return CutRepair(graph, unitOf, fragment, apart).Run(maxAtoms);
}

} // namespace fragmenter
} // namespace mmp
