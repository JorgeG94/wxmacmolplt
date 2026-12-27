#include "ReactionPath.h"

#include "Frame.h"
#include "Math3D.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace mmp {

namespace {

using Neighbors = std::vector<std::vector<std::size_t>>;
/// Entry i is the product's atom that is atom i of the reactant.
using AtomMap = std::vector<std::size_t>;

std::size_t Index(long value) { return static_cast<std::size_t>(value); }

std::vector<CPoint3D> Places(const ::Frame & frame) {
	std::vector<CPoint3D> places;
	for (const mpAtom & atom : frame.GetAtoms()) places.push_back(atom.Position);
	return places;
}

std::vector<double> Coordinates(const ::Frame & frame) {
	std::vector<double> x;
	for (const mpAtom & atom : frame.GetAtoms())
		x.insert(x.end(), {atom.Position.x, atom.Position.y, atom.Position.z});
	return x;
}

std::vector<std::pair<long, long>> BondedPairs(const ::Frame & frame) {
	std::vector<std::pair<long, long>> pairs;
	for (const Bond & bond : frame.GetBonds())
		if (bond.Order != BondOrder::kHydrogenBond)
			pairs.emplace_back(std::min(bond.Atom1, bond.Atom2), std::max(bond.Atom1, bond.Atom2));
	std::sort(pairs.begin(), pairs.end());
	pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
	return pairs;
}

/// Ascending for each atom.
Neighbors NeighborsOf(const ::Frame & frame) {
	Neighbors neighbors(Index(frame.GetNumAtoms()));
	for (const auto & [atom1, atom2] : BondedPairs(frame)) {
		neighbors[Index(atom1)].push_back(Index(atom2));
		neighbors[Index(atom2)].push_back(Index(atom1));
	}
	for (std::vector<std::size_t> & list : neighbors) std::sort(list.begin(), list.end());
	return neighbors;
}

/// The search for MatchAtoms.
class AtomMatcher {
public:
	AtomMatcher(const ::Frame & reactant, const ::Frame & product)
		: count_(Index(reactant.GetNumAtoms())), reactantPlaces_(Places(reactant)),
		  productPlaces_(Places(product)), reactantNeighbors_(NeighborsOf(reactant)),
		  productNeighbors_(NeighborsOf(product)) {
		for (const mpAtom & atom : reactant.GetAtoms()) reactantTypes_.push_back(atom.GetType());
		for (const mpAtom & atom : product.GetAtoms()) productTypes_.push_back(atom.GetType());
		CompareSurroundings();
	}

	AtomMap Best() const {
		AtomMap own(count_);
		std::iota(own.begin(), own.end(), std::size_t{0});
		const bool ownFits = reactantTypes_ == productTypes_;

		AtomMap best = Refined(Grow(nullptr, {}));
		// Two alike groups on one atom may have changed places, which leaves the structures a
		// bad fit from which the right places do not show. So exchange them and look again.
		for (std::size_t atom = 0; atom < count_ && count_ <= kMostAtomsExchanged; atom++)
			for (std::size_t i : reactantNeighbors_[atom])
				for (std::size_t j : reactantNeighbors_[atom]) {
					if (j >= i || reactantNeighbors_[i].size() < 2 ||
						reactantNeighbors_[j].size() < 2 || Alike(i, best[j]) < Alike(i, best[i]) ||
						Alike(j, best[i]) < Alike(j, best[j]))
						continue;
					const std::vector<CPoint3D> placed = Superimposed(best);
					AtomMap other = Refined(Grow(&placed, {{i, best[j]}, {j, best[i]}}));
					if (Better(other, best)) best = std::move(other);
				}
		return ownFits && SharedBonds(own) >= SharedBonds(best) ? own : best;
	}

private:
	static constexpr int kPasses = 5;
	/// How far, in bonds, the surroundings of two atoms are compared.
	static constexpr int kRounds = 6;

	/// Beyond this many atoms exchanging groups takes too long.
	static constexpr std::size_t kMostAtomsExchanged = 200;

	int Alike(std::size_t i, std::size_t j) const { return alike_[i * count_ + j]; }

	/// Bonds alone do not tell alike groups apart. Which of them goes where shows once the
	/// structures lie on each other, and that gets better with the map.
	AtomMap Refined(AtomMap map) const {
		Improve(map);
		for (int pass = 0; pass < kPasses; pass++) {
			const std::vector<CPoint3D> placed = Superimposed(map);
			AtomMap next = Grow(&placed, {});
			Improve(next);
			if (!Better(next, map)) break;
			map = std::move(next);
		}
		return map;
	}

	/// Sets alike_: over how many bonds the surroundings of two atoms are the same.
	void CompareSurroundings() {
		alike_.assign(count_ * count_, -1);
		std::vector<int> a(reactantTypes_.begin(), reactantTypes_.end());
		std::vector<int> b(productTypes_.begin(), productTypes_.end());
		for (int round = 0; round <= kRounds; round++) {
			for (std::size_t i = 0; i < count_; i++)
				for (std::size_t j = 0; j < count_; j++)
					if (a[i] == b[j] && alike_[i * count_ + j] == round - 1)
						alike_[i * count_ + j] = round;
			// Atoms get the same number when they and their neighbors had the same ones
			std::map<std::pair<int, std::vector<int>>, int> numbers;
			const auto renumber = [&numbers](std::vector<int> & labels, const Neighbors & bonded) {
				std::vector<int> next;
				for (std::size_t i = 0; i < labels.size(); i++) {
					std::vector<int> around;
					for (std::size_t other : bonded[i]) around.push_back(labels[other]);
					std::sort(around.begin(), around.end());
					next.push_back(numbers
									   .try_emplace({labels[i], std::move(around)},
													static_cast<int>(numbers.size()))
									   .first->second);
				}
				labels = std::move(next);
			};
			renumber(a, reactantNeighbors_);
			renumber(b, productNeighbors_);
		}
	}

	/// The product's atoms, as mapped, moved onto the reactant.
	std::vector<CPoint3D> Superimposed(const AtomMap & map) const {
		std::vector<CPoint3D> mapped;
		for (std::size_t j : map) mapped.push_back(productPlaces_[j]);
		Matrix4D transform;
		Superposition(mapped, reactantPlaces_, transform);
		std::vector<CPoint3D> placed(count_);
		for (std::size_t j = 0; j < count_; j++)
			Rotate3DPt(transform, productPlaces_[j], &placed[j]);
		return placed;
	}

	/// Pairs one atom after another, those of fixed first: next to atoms already paired first, then the most alike,
	/// then the nearest (with the product's atoms at placed) or first.
	AtomMap Grow(const std::vector<CPoint3D> * placed,
				 const std::vector<std::pair<std::size_t, std::size_t>> & fixed) const {
		std::vector<double> score(count_ * count_);
		for (std::size_t i = 0; i < count_; i++)
			for (std::size_t j = 0; j < count_; j++) {
				const double distance =
					placed ? (reactantPlaces_[i] - (*placed)[j]).Magnitude() : (i == j ? 0.0 : 1.0);
				score[i * count_ + j] = alike_[i * count_ + j] + 0.9 * std::exp(-0.5 * distance);
			}
		for (const auto & [i, j] : fixed) score[i * count_ + j] = 1.0e6;
		AtomMap map(count_);
		std::vector<bool> mapped(count_), used(count_);
		for (std::size_t step = 0; step < count_; step++) {
			std::size_t atom = 0, partner = 0;
			double best = -1.0;
			for (std::size_t i = 0; i < count_; i++) {
				if (mapped[i]) continue;
				for (std::size_t j = 0; j < count_; j++) {
					if (used[j] || alike_[i * count_ + j] < 0 || score[i * count_ + j] <= best)
						continue;
					best = score[i * count_ + j];
					atom = i;
					partner = j;
				}
			}
			map[atom] = partner;
			mapped[atom] = used[partner] = true;
			for (std::size_t i : reactantNeighbors_[atom])
				for (std::size_t j : productNeighbors_[partner]) score[i * count_ + j] += 100.0;
		}
		return map;
	}

	/// The bonds of reactant atom i that the product has too, if j stands for i.
	long Shared(const AtomMap & map, std::size_t i, std::size_t j) const {
		const std::vector<std::size_t> & bonded = productNeighbors_[j];
		return std::count_if(
			reactantNeighbors_[i].begin(), reactantNeighbors_[i].end(), [&](std::size_t other) {
				return std::binary_search(bonded.begin(), bonded.end(), map[other]);
			});
	}
	/// Twice the number of bonds both have.
	long SharedBonds(const AtomMap & map) const {
		long shared = 0;
		for (std::size_t i = 0; i < count_; i++) shared += Shared(map, i, map[i]);
		return shared;
	}

	double SquaredDistance(std::size_t i, const CPoint3D & place) const {
		const CPoint3D offset = reactantPlaces_[i] - place;
		return static_cast<double>(offset.x) * offset.x + static_cast<double>(offset.y) * offset.y +
			   static_cast<double>(offset.z) * offset.z;
	}
	bool Better(const AtomMap & a, const AtomMap & b) const {
		const long bondsA = SharedBonds(a), bondsB = SharedBonds(b);
		if (bondsA != bondsB) return bondsA > bondsB;
		const auto apart = [this](const AtomMap & map) {
			const std::vector<CPoint3D> placed = Superimposed(map);
			double sum = 0.0;
			for (std::size_t i = 0; i < count_; i++) sum += SquaredDistance(i, placed[map[i]]);
			return sum;
		};
		return apart(a) < apart(b) - 1.0e-6;
	}

	/// Exchanges two atoms wherever that keeps more bonds or, keeping as many, brings them
	/// closer.
	void Improve(AtomMap & map) const {
		const std::vector<CPoint3D> placed = Superimposed(map);
		bool changed = true;
		for (std::size_t pass = 0; changed && pass <= count_; pass++) {
			changed = false;
			for (std::size_t i = 0; i < count_; i++)
				for (std::size_t j = 0; j < i; j++) {
					if (reactantTypes_[i] != reactantTypes_[j]) continue;
					const long before = Shared(map, i, map[i]) + Shared(map, j, map[j]);
					const double apart =
						SquaredDistance(i, placed[map[i]]) + SquaredDistance(j, placed[map[j]]);
					std::swap(map[i], map[j]);
					const long after = Shared(map, i, map[i]) + Shared(map, j, map[j]);
					const double newApart =
						SquaredDistance(i, placed[map[i]]) + SquaredDistance(j, placed[map[j]]);
					if (after > before || (after == before && newApart < apart - 1.0e-6))
						changed = true;
					else
						std::swap(map[i], map[j]);
				}
		}
	}

	std::size_t count_;
	std::vector<short> reactantTypes_, productTypes_;
	std::vector<CPoint3D> reactantPlaces_, productPlaces_;
	Neighbors reactantNeighbors_, productNeighbors_;
	std::vector<int> alike_; ///< count_ x count_; -1 for different elements
};

/// A structure and how badly its distances fit those wanted of it.
struct Fit {
	std::vector<double> x;
	double error = 0.0;
	std::vector<double> gradient;
};

/// distances holds those of atom 1 to 0, 2 to 0, 2 to 1 and so on.
Fit FitAt(std::vector<double> x, const std::vector<double> & distances) {
	Fit fit;
	fit.x = std::move(x);
	fit.gradient.assign(fit.x.size(), 0.0);
	std::size_t pair = 0;
	for (std::size_t i = 0; i < fit.x.size(); i += 3)
		for (std::size_t j = 0; j < i; j += 3, pair++) {
			const double wanted = distances[pair];
			if (!(wanted > 0.0)) continue; // the same place in both ends
			const std::array<double, 3> offset = {fit.x[i] - fit.x[j], fit.x[i + 1] - fit.x[j + 1],
												  fit.x[i + 2] - fit.x[j + 2]};
			const double distance = std::hypot(offset[0], offset[1], offset[2]);
			// Short distances matter most
			const double weight = 1.0 / (wanted * wanted * wanted * wanted);
			fit.error += weight * (distance - wanted) * (distance - wanted);
			if (distance < 1.0e-9) continue;
			const double slope = 2.0 * weight * (distance - wanted) / distance;
			for (std::size_t k = 0; k < 3; k++) {
				fit.gradient[i + k] += slope * offset[k];
				fit.gradient[j + k] -= slope * offset[k];
			}
		}
	return fit;
}

std::vector<double> DistancesOf(const std::vector<double> & x) {
	std::vector<double> distances;
	for (std::size_t i = 0; i < x.size(); i += 3)
		for (std::size_t j = 0; j < i; j += 3)
			distances.push_back(std::hypot(x[i] - x[j], x[i + 1] - x[j + 1], x[i + 2] - x[j + 2]));
	return distances;
}

/// Moves the atoms until their distances fit, by gradient descent with Barzilai and
/// Borwein's step.
std::vector<double> FitDistances(std::vector<double> start, const std::vector<double> & distances) {
	constexpr int kMostSteps = 1000;
	constexpr double kLongestMove = 0.1; // of a coordinate in one step, Angstrom
	constexpr double kSmallMove = 1.0e-5;
	Fit fit = FitAt(std::move(start), distances);
	std::vector<double> best = fit.x;
	double bestError = fit.error;
	double step = 0.1;
	for (int i = 0; i < kMostSteps; i++) {
		double largest = 0.0;
		for (double value : fit.gradient) largest = std::max(largest, std::fabs(value));
		if (step * largest < kSmallMove) break;
		const double part = std::min(step, kLongestMove / largest);
		std::vector<double> x = fit.x;
		for (std::size_t k = 0; k < x.size(); k++) x[k] -= part * fit.gradient[k];
		Fit next = FitAt(std::move(x), distances);
		double moved = 0.0, curved = 0.0;
		for (std::size_t k = 0; k < next.x.size(); k++) {
			const double move = next.x[k] - fit.x[k];
			moved += move * move;
			curved += move * (next.gradient[k] - fit.gradient[k]);
		}
		step = curved > 0.0 ? moved / curved : 2.0 * part;
		fit = std::move(next);
		if (fit.error < bestError) {
			bestError = fit.error;
			best = fit.x;
		}
	}
	return best;
}

/// Small and different for each coordinate, but always the same.
double Nudge(std::size_t coordinate) {
	return 0.05 * std::sin(1.0 + 2.4 * static_cast<double>(coordinate));
}

std::vector<CPoint3D> AsPoints(const std::vector<double> & x) {
	std::vector<CPoint3D> points;
	for (std::size_t i = 0; i < x.size(); i += 3)
		points.emplace_back(static_cast<float>(x[i]), static_cast<float>(x[i + 1]),
							static_cast<float>(x[i + 2]));
	return points;
}

} // namespace

bool SameAtoms(const ::Frame & a, const ::Frame & b) {
	return std::equal(
		a.GetAtoms().begin(), a.GetAtoms().end(), b.GetAtoms().begin(), b.GetAtoms().end(),
		[](const mpAtom & one, const mpAtom & other) { return one.GetType() == other.GetType(); });
}

bool CanStartPath(const ::Frame & frame) {
	const std::vector<mpAtom> & atoms = frame.GetAtoms();
	return !atoms.empty() && std::none_of(atoms.begin(), atoms.end(), [](const mpAtom & atom) {
		return atom.IsEffectiveFragment() || atom.IsSIMOMMAtom();
	});
}

std::vector<BondChange> BondChanges(const ::Frame & reactant, const ::Frame & product) {
	const std::vector<std::pair<long, long>> before = BondedPairs(reactant);
	const std::vector<std::pair<long, long>> after = BondedPairs(product);
	std::vector<BondChange> changes;
	for (const auto & pair : before)
		if (!std::binary_search(after.begin(), after.end(), pair))
			changes.push_back({pair.first, pair.second, false});
	for (const auto & pair : after)
		if (!std::binary_search(before.begin(), before.end(), pair))
			changes.push_back({pair.first, pair.second, true});
	return changes;
}

std::optional<std::vector<long>> MatchAtoms(const ::Frame & reactant, const ::Frame & product) {
	const auto elements = [](const ::Frame & frame) {
		std::vector<short> types;
		for (const mpAtom & atom : frame.GetAtoms()) types.push_back(atom.GetType());
		std::sort(types.begin(), types.end());
		return types;
	};
	if (elements(reactant) != elements(product)) return std::nullopt;
	if (reactant.GetNumAtoms() == 0) return std::vector<long>();
	const AtomMap map = AtomMatcher(reactant, product).Best();
	return std::vector<long>(map.begin(), map.end());
}

void ReorderAtoms(::Frame & frame, const std::vector<long> & order) {
	const std::size_t count = Index(frame.GetNumAtoms());
	std::vector<long> places(count, -1); // where each atom goes
	bool valid = order.size() == count;
	for (std::size_t i = 0; valid && i < count; i++) {
		valid = order[i] >= 0 && Index(order[i]) < count && places[Index(order[i])] < 0;
		if (valid) places[Index(order[i])] = static_cast<long>(i);
	}
	if (!valid) throw std::invalid_argument("ReorderAtoms: not a permutation of the atoms");

	std::vector<mpAtom> atoms;
	for (long atom : order) atoms.push_back(frame.GetAtom(atom));
	std::vector<Bond> bonds = frame.GetBonds();
	for (Bond & bond : bonds) {
		const long atom1 = places[Index(bond.Atom1)], atom2 = places[Index(bond.Atom2)];
		bond.Atom1 = std::max(atom1, atom2); // as Frame::AddBond stores them
		bond.Atom2 = std::min(atom1, atom2);
	}
	std::vector<CPoint3D> offsets;
	if (!frame.GetSpecialAtomOffsets().empty())
		for (long atom : order) offsets.push_back(frame.GetSpecialAtomOffsets()[Index(atom)]);
	frame.RestoreAtomsAndBonds(atoms, bonds, offsets, Fragmentation());
}

void Superposition(const std::vector<CPoint3D> & points, const std::vector<CPoint3D> & target,
				   Matrix4D transform) {
	if (points.empty() || points.size() != target.size())
		throw std::invalid_argument("Superposition: as many points as targets are needed");
	using Vector = std::array<double, 3>;
	const auto vector = [](const CPoint3D & p) { return Vector{p.x, p.y, p.z}; };
	const auto center = [&vector](const std::vector<CPoint3D> & all) {
		Vector sum = {};
		for (const CPoint3D & p : all)
			for (std::size_t k = 0; k < 3; k++)
				sum[k] += vector(p)[k] / static_cast<double>(all.size());
		return sum;
	};
	const Vector from = center(points), to = center(target);
	double s[3][3] = {};
	for (std::size_t i = 0; i < points.size(); i++)
		for (std::size_t a = 0; a < 3; a++)
			for (std::size_t b = 0; b < 3; b++)
				s[a][b] += (vector(points[i])[a] - from[a]) * (vector(target[i])[b] - to[b]);

	// Horn's method: the rotation is the quaternion that is the highest eigenvector of this
	// matrix, whose lower triangle is stored row by row.
	double matrix[10] = {s[0][0] + s[1][1] + s[2][2], s[1][2] - s[2][1],
						 s[0][0] - s[1][1] - s[2][2], s[2][0] - s[0][2],
						 s[0][1] + s[1][0],           -s[0][0] + s[1][1] - s[2][2],
						 s[0][1] - s[1][0],           s[2][0] + s[0][2],
						 s[1][2] + s[2][1],           -s[0][0] - s[1][1] + s[2][2]};
	double vectors[16], values[4];
	SymmetricJacobiDiagonalization(matrix, vectors, values, 4, 4);
	// Each vector is a column, in ascending order of the eigenvalues
	const double w = vectors[3], x = vectors[7], y = vectors[11], z = vectors[15];
	const double r[3][3] = {
		{w * w + x * x - y * y - z * z, 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)},
		{2.0 * (x * y + w * z), w * w - x * x + y * y - z * z, 2.0 * (y * z - w * x)},
		{2.0 * (x * z - w * y), 2.0 * (y * z + w * x), w * w - x * x - y * y + z * z}};
	InitRotationMatrix(transform);
	for (std::size_t a = 0; a < 3; a++) {
		double shift = to[a];
		for (std::size_t b = 0; b < 3; b++) {
			transform[b][a] = static_cast<float>(r[a][b]);
			shift -= r[a][b] * from[b];
		}
		transform[3][a] = static_cast<float>(shift);
	}
}

std::vector<std::vector<double>> InterpolatePath(const std::vector<double> & start,
												 const std::vector<double> & end, long points,
												 PathKind kind) {
	if (start.size() != end.size() || start.size() % 3 != 0 || points < 1)
		throw std::invalid_argument("InterpolatePath: two structures and a point are needed");
	const std::vector<double> startDistances = DistancesOf(start), endDistances = DistancesOf(end);
	const auto between = [](const std::vector<double> & a, const std::vector<double> & b,
							double part) {
		std::vector<double> result(a.size());
		for (std::size_t i = 0; i < a.size(); i++) result[i] = (1.0 - part) * a[i] + part * b[i];
		return result;
	};

	std::vector<std::vector<double>> line;
	std::vector<std::vector<double>> wanted;
	bool collides = false;
	for (long point = 1; point <= points; point++) {
		const double part = static_cast<double>(point) / static_cast<double>(points + 1);
		line.push_back(between(start, end, part));
		if (kind == PathKind::StraightLine) continue;
		wanted.push_back(between(startDistances, endDistances, part));
		const std::vector<double> distances = DistancesOf(line.back());
		for (std::size_t i = 0; i < distances.size(); i++)
			collides = collides || distances[i] < 0.5 * wanted.back()[i];
	}
	if (kind == PathKind::StraightLine) return line;

	std::vector<std::vector<double>> path;
	for (std::size_t i = 0; i < line.size(); i++) {
		std::vector<double> x = line[i];
		// Atoms that meet head-on need to know on which side to pass, the same one in every
		// structure. Without that a symmetric path stays symmetric.
		if (collides)
			for (std::size_t k = 0; k < x.size(); k++) x[k] += Nudge(k);
		x = FitDistances(std::move(x), wanted[i]);
		// The distances say nothing about the orientation
		Matrix4D transform;
		if (!x.empty()) Superposition(AsPoints(x), AsPoints(line[i]), transform);
		for (std::size_t k = 0; k < x.size(); k += 3) {
			const std::array<double, 3> old = {x[k], x[k + 1], x[k + 2]};
			for (std::size_t a = 0; a < 3; a++)
				x[k + a] = transform[0][a] * old[0] + transform[1][a] * old[1] +
						   transform[2][a] * old[2] + transform[3][a];
		}
		path.push_back(std::move(x));
	}
	return path;
}

std::vector<const ::Frame *> InsertPath(MoleculeData & data, long reactant, long points,
										PathKind kind, WinPrefs & prefs) {
	const ::Frame * const first = reactant < 0 ? nullptr : data.GetFrame(reactant);
	const ::Frame * const last = first ? data.GetFrame(reactant + 1) : nullptr;
	if (!last || !CanStartPath(*first) || !CanStartPath(*last) || !SameAtoms(*first, *last) ||
		points < 1)
		throw std::invalid_argument("InsertPath: no reactant and product with the same atoms");

	data.SetCurrentFrame(reactant + 2); // counts from 1
	data.SuperimposeCurrentFrame(*first);
	const std::vector<std::vector<double>> path =
		InterpolatePath(Coordinates(*first), Coordinates(*last), points, kind);

	std::vector<Bond> kept;
	const std::vector<std::pair<long, long>> productBonds = BondedPairs(*last);
	for (const Bond & bond : first->GetBonds())
		if (std::binary_search(
				productBonds.begin(), productBonds.end(),
				std::make_pair(std::min(bond.Atom1, bond.Atom2), std::max(bond.Atom1, bond.Atom2))))
			kept.push_back(bond);

	std::vector<const ::Frame *> frames;
	data.SetCurrentFrame(reactant + 1);
	for (const std::vector<double> & x : path) {
		std::vector<mpAtom> atoms = first->GetAtoms();
		for (std::size_t i = 0; i < atoms.size(); i++) {
			atoms[i].Position =
				CPoint3D(static_cast<float>(x[3 * i]), static_cast<float>(x[3 * i + 1]),
						 static_cast<float>(x[3 * i + 2]));
			atoms[i].SetSelectState(false);
		}
		::Frame * const frame = data.AddFrame(first->GetNumAtoms(), static_cast<long>(kept.size()));
		frame->RestoreAtomsAndBonds(atoms, kept, {}, first->GetFrameFragmentation());
		if (prefs.GetAutoBond()) {
			Progress progress;
			frame->SetBonds(&prefs, false, &progress);
		}
		frames.push_back(frame);
	}
	data.SetCurrentFrame(reactant + 1 + (points + 1) / 2);
	return frames;
}

} // namespace mmp
