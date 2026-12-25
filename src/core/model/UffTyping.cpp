#include "UffTyping.h"

#include "CoreError.h"
#include "Frame.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <utility>

namespace mmp {

namespace {

constexpr double kDegree = 3.14159265358979323846 / 180.0;
/// Three bonds whose angles add up to more than this are taken for planar. Tetrahedral
/// bonds give 328 degrees, planar ones 360.
constexpr double kPlanarAngleSum = 350.0;
/// Two bonds wider apart than this are taken for linear.
constexpr double kLinearAngle = 160.0;

enum Element { H = 1, B = 5, C = 6, N = 7, O = 8, P = 15, S = 16 };

class Perception {
public:
	explicit Perception(const ::Frame & frame);
	UffTopology Run();

private:
	struct Link {
		std::size_t atom1, atom2;
		BondOrder order;
		bool aromatic;

		std::size_t Other(std::size_t atom) const { return atom == atom1 ? atom2 : atom1; }
		bool Multiple() const {
			return aromatic || order == BondOrder::kDoubleBond || order == BondOrder::kTripleBond;
		}
	};
	using Ring = std::vector<std::size_t>;

	std::size_t Count(std::size_t atom) const { return links_[atom].size(); }
	double Angle(std::size_t atom, std::size_t a, std::size_t b) const;
	bool Planar(std::size_t atom) const;
	bool Bent(std::size_t atom) const;
	bool HasMultiple(std::size_t atom) const;
	int CountOrder(std::size_t atom, BondOrder order) const;
	/// How many oxygens without other neighbours the atom has.
	int TerminalOxygens(std::size_t atom) const;
	bool IsTerminalOxygen(std::size_t atom) const {
		return elements_[atom] == O && Count(atom) == 1;
	}

	void FindShapes();
	bool LinearShape(std::size_t atom) const;
	bool TrigonalCarbon(std::size_t atom) const;
	bool TrigonalNitrogen(std::size_t atom) const;
	bool SharesOxygens(std::size_t atom) const;

	void CompleteRings();
	void FindAromaticRings();
	std::vector<Ring> RingsOf(const std::vector<bool> & candidate) const;
	void ExtendRing(Ring & path, const std::vector<bool> & candidate,
					std::vector<Ring> & rings) const;
	int PiElectrons(std::size_t atom, const Ring & ring,
					const std::set<std::size_t> & ringLinks) const;

	bool Conjugated(std::size_t atom) const;
	bool Unassigned(std::size_t atom) const;
	bool Carbonyl(std::size_t atom) const;
	const UffParameters * TypeOf(std::size_t atom) const;
	const UffParameters * CarbonType(std::size_t atom) const;
	const UffParameters * NitrogenType(std::size_t atom) const;
	const UffParameters * OxygenType(std::size_t atom) const;
	const UffParameters * PhosphorusType(std::size_t atom) const;
	const UffParameters * SulfurType(std::size_t atom) const;
	double OrderOf(const Link & link) const;

	std::vector<int> elements_;
	std::vector<CPoint3D> positions_;
	std::vector<Link> bonds_;
	std::vector<std::vector<std::size_t>> links_; ///< per atom, indices into bonds_
	std::vector<bool> linear_, trigonal_, sharesOxygens_, aromatic_;
};

Perception::Perception(const ::Frame & frame) {
	const std::size_t count = static_cast<std::size_t>(frame.GetNumAtoms());
	for (const mpAtom & atom : frame.GetAtoms()) {
		const CPoint3D & p = atom.Position;
		const std::string number = std::to_string(elements_.size() + 1);
		if (!FirstUffType(atom.GetType()))
			throw Error("The Universal Force Field has no parameters for atom " + number +
						" (atomic number " + std::to_string(atom.GetType()) + ").");
		if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
			throw Error("The coordinates of atom " + number + " are not numbers.");
		elements_.push_back(atom.GetType());
		positions_.push_back(p);
	}
	links_.resize(count);
	// A frame does not promise that a pair is bonded only once.
	std::set<std::pair<long, long>> seen;
	for (const Bond & bond : frame.GetBonds()) {
		const long a = std::min(bond.Atom1, bond.Atom2), b = std::max(bond.Atom1, bond.Atom2);
		if (bond.Order == BondOrder::kHydrogenBond || a < 0 || a == b || b >= frame.GetNumAtoms() ||
			!seen.emplace(a, b).second)
			continue;
		const std::size_t atom1 = static_cast<std::size_t>(a), atom2 = static_cast<std::size_t>(b);
		links_[atom1].push_back(bonds_.size());
		links_[atom2].push_back(bonds_.size());
		bonds_.push_back({atom1, atom2, bond.Order, bond.Order == BondOrder::kAromaticBond});
	}
}

double Perception::Angle(std::size_t atom, std::size_t a, std::size_t b) const {
	const CPoint3D u = positions_[a] - positions_[atom], v = positions_[b] - positions_[atom];
	const auto dot = [](const CPoint3D & p, const CPoint3D & q) {
		return static_cast<double>(p.x) * q.x + static_cast<double>(p.y) * q.y +
			   static_cast<double>(p.z) * q.z;
	};
	const double lengths = std::sqrt(dot(u, u) * dot(v, v));
	if (!(lengths > 0.0)) return 0.0;
	return std::acos(std::clamp(dot(u, v) / lengths, -1.0, 1.0)) / kDegree;
}

/// Of an atom with three neighbours.
bool Perception::Planar(std::size_t atom) const {
	const std::size_t a = bonds_[links_[atom][0]].Other(atom);
	const std::size_t b = bonds_[links_[atom][1]].Other(atom);
	const std::size_t c = bonds_[links_[atom][2]].Other(atom);
	return Angle(atom, a, b) + Angle(atom, b, c) + Angle(atom, a, c) > kPlanarAngleSum;
}

/// Of an atom with two neighbours.
bool Perception::Bent(std::size_t atom) const {
	return Angle(atom, bonds_[links_[atom][0]].Other(atom), bonds_[links_[atom][1]].Other(atom)) <=
		   kLinearAngle;
}

bool Perception::HasMultiple(std::size_t atom) const {
	return std::any_of(links_[atom].begin(), links_[atom].end(),
					   [this](std::size_t link) { return bonds_[link].Multiple(); });
}

int Perception::CountOrder(std::size_t atom, BondOrder order) const {
	return static_cast<int>(
		std::count_if(links_[atom].begin(), links_[atom].end(),
					  [&](std::size_t link) { return bonds_[link].order == order; }));
}

int Perception::TerminalOxygens(std::size_t atom) const {
	return static_cast<int>(
		std::count_if(links_[atom].begin(), links_[atom].end(), [&](std::size_t link) {
			return IsTerminalOxygen(bonds_[link].Other(atom));
		}));
}

/// Of carbon and nitrogen.
bool Perception::LinearShape(std::size_t atom) const {
	const bool orders = CountOrder(atom, BondOrder::kTripleBond) > 0 ||
						CountOrder(atom, BondOrder::kDoubleBond) > 1;
	if (Count(atom) == 1) return orders;
	return Count(atom) == 2 && (orders || !Bent(atom));
}

bool Perception::TrigonalCarbon(std::size_t atom) const {
	if (Count(atom) == 3) return HasMultiple(atom) || Planar(atom);
	return Count(atom) < 3 && !linear_[atom] && HasMultiple(atom);
}

/// A nitrogen is trigonal by its own multiple bonds or because its lone pair joins those of
/// a neighbour, as in an amide.
bool Perception::TrigonalNitrogen(std::size_t atom) const {
	if (Count(atom) > 3 || linear_[atom]) return false;
	if (HasMultiple(atom) || TerminalOxygens(atom) > 1) return true;
	if (Count(atom) < 2) return false;
	return std::any_of(links_[atom].begin(), links_[atom].end(), [&](std::size_t link) {
		const std::size_t other = bonds_[link].Other(atom);
		return (elements_[other] == C && trigonal_[other]) ||
			   (elements_[other] == N && Count(other) < 4 && !linear_[other] && HasMultiple(other));
	});
}

void Perception::FindShapes() {
	const std::size_t count = elements_.size();
	linear_.assign(count, false);
	trigonal_.assign(count, false);
	sharesOxygens_.assign(count, false);
	aromatic_.assign(count, false);
	for (std::size_t i = 0; i < count; i++)
		linear_[i] = (elements_[i] == C || elements_[i] == N) && LinearShape(i);
	// The end of a nitrile, whatever the order that was guessed
	for (std::size_t i = 0; i < count; i++)
		if (elements_[i] == N && Count(i) == 1) {
			const std::size_t other = bonds_[links_[i][0]].Other(i);
			if (elements_[other] == C && linear_[other]) linear_[i] = true;
		}
	for (std::size_t i = 0; i < count; i++)
		if (elements_[i] == C) trigonal_[i] = TrigonalCarbon(i);
	CompleteRings();
	// After the carbons, which it depends on
	for (std::size_t i = 0; i < count; i++)
		if (elements_[i] == N) trigonal_[i] = TrigonalNitrogen(i);
	// Before the aromatic bonds are known: they would hide that no bond of a carbon was double
	for (std::size_t i = 0; i < count; i++) sharesOxygens_[i] = SharesOxygens(i);
}

/// Adds to rings those of five and six candidate atoms that continue path. Each is found
/// once: from its lowest atom, in the direction of the lower of its neighbours.
void Perception::ExtendRing(Ring & path, const std::vector<bool> & candidate,
							std::vector<Ring> & rings) const {
	const std::size_t last = path.back();
	for (std::size_t link : links_[last]) {
		const std::size_t next = bonds_[link].Other(last);
		if (next == path.front() && path.size() >= 5 && path[1] < path.back())
			rings.push_back(path);
		if (path.size() == 6 || next <= path.front() || !candidate[next] ||
			std::find(path.begin(), path.end(), next) != path.end())
			continue;
		path.push_back(next);
		ExtendRing(path, candidate, rings);
		path.pop_back();
	}
}

std::vector<Perception::Ring> Perception::RingsOf(const std::vector<bool> & candidate) const {
	std::vector<Ring> rings;
	for (std::size_t i = 0; i < candidate.size(); i++) {
		if (!candidate[i]) continue;
		Ring path(1, i);
		ExtendRing(path, candidate, rings);
	}
	return rings;
}

/// In a badly drawn aromatic ring a carbon can be neither flat nor near enough to a
/// neighbour for a double bond. With three neighbours, in a ring where every carbon has
/// three and at least half of them are trigonal, it is trigonal as well.
void Perception::CompleteRings() {
	const std::size_t count = elements_.size();
	std::vector<bool> candidate(count, false);
	for (std::size_t i = 0; i < count; i++)
		candidate[i] = (elements_[i] == C && (trigonal_[i] || Count(i) == 3)) ||
					   (elements_[i] == N && !linear_[i] && Count(i) < 4) ||
					   ((elements_[i] == O || elements_[i] == S) && Count(i) == 2);
	std::vector<std::size_t> found;
	for (const Ring & ring : RingsOf(candidate)) {
		std::size_t carbons = 0, trigonal = 0;
		for (std::size_t atom : ring) {
			if (elements_[atom] == C) carbons++;
			if (trigonal_[atom]) trigonal++;
		}
		if (trigonal > 0 && 2 * trigonal >= carbons)
			found.insert(found.end(), ring.begin(), ring.end());
	}
	for (std::size_t atom : found)
		if (elements_[atom] == C) trigonal_[atom] = true;
}

int Perception::PiElectrons(std::size_t atom, const Ring & ring,
							const std::set<std::size_t> & ringLinks) const {
	if (elements_[atom] == O || elements_[atom] == S) return 2;
	if (elements_[atom] == N) return Count(atom) == 3 && !HasMultiple(atom) ? 2 : 1;
	// A carbon gives its electron to a double bond that leaves the rings, as in a quinone.
	if (sharesOxygens_[atom]) return 0;
	for (std::size_t link : links_[atom]) {
		const std::size_t other = bonds_[link].Other(atom);
		if (bonds_[link].Multiple() && !ringLinks.count(link) &&
			std::find(ring.begin(), ring.end(), other) == ring.end())
			return 0;
	}
	return 1;
}

/// Hueckel's rule for each ring of five or six on its own; fused rings of six electrons
/// each, such as those of naphthalene, need no more.
void Perception::FindAromaticRings() {
	const std::size_t count = elements_.size();
	std::vector<bool> candidate(count, false);
	for (std::size_t i = 0; i < count; i++)
		candidate[i] = trigonal_[i] || ((elements_[i] == O || elements_[i] == S) && Count(i) == 2);
	const std::vector<Ring> rings = RingsOf(candidate);

	const auto linksOf = [this](const Ring & ring) {
		std::vector<std::size_t> links;
		for (std::size_t i = 0; i < ring.size(); i++) {
			const std::size_t next = ring[(i + 1) % ring.size()];
			for (std::size_t link : links_[ring[i]])
				if (bonds_[link].Other(ring[i]) == next) links.push_back(link);
		}
		return links;
	};
	std::set<std::size_t> ringLinks;
	for (const Ring & ring : rings)
		for (std::size_t link : linksOf(ring)) ringLinks.insert(link);
	std::set<std::size_t> found;
	for (const Ring & ring : rings) {
		int electrons = 0;
		for (std::size_t atom : ring) electrons += PiElectrons(atom, ring, ringLinks);
		if (electrons != 6) continue;
		for (std::size_t link : linksOf(ring)) found.insert(link);
	}
	// Only now, so that no ring's count depends on the rings before it
	for (std::size_t link : found) bonds_[link].aromatic = true;
	for (const Link & bond : bonds_)
		if (bond.aromatic) aromatic_[bond.atom1] = aromatic_[bond.atom2] = true;
}

/// Whether a trigonal carbon's or nitrogen's double bond is spread over its terminal
/// oxygens: a carbonyl, a carboxylate, a nitro group.
bool Perception::SharesOxygens(std::size_t atom) const {
	if (!trigonal_[atom] || TerminalOxygens(atom) == 0) return false;
	if (!HasMultiple(atom)) return true;
	return std::any_of(links_[atom].begin(), links_[atom].end(), [&](std::size_t link) {
		return bonds_[link].Multiple() && IsTerminalOxygen(bonds_[link].Other(atom));
	});
}

/// Whether the atom is trigonal by its shape but nothing says where its double bond is.
bool Perception::Unassigned(std::size_t atom) const {
	return elements_[atom] == C && trigonal_[atom] && !HasMultiple(atom) && !sharesOxygens_[atom];
}

/// Whether the atom is a carbon doubly bonded to oxygen, nitrogen or sulfur outside an
/// aromatic ring, so that a nitrogen on it is that of an amide or an amidine.
bool Perception::Carbonyl(std::size_t atom) const {
	if (elements_[atom] != C || !trigonal_[atom] || aromatic_[atom]) return false;
	if (sharesOxygens_[atom]) return true;
	return std::any_of(links_[atom].begin(), links_[atom].end(), [&](std::size_t link) {
		const int other = elements_[bonds_[link].Other(atom)];
		return bonds_[link].Multiple() && (other == N || other == O || other == S);
	});
}

/// Whether a trigonal atom has a single bond to another, or to the lone pair of an oxygen.
bool Perception::Conjugated(std::size_t atom) const {
	if (aromatic_[atom] || TerminalOxygens(atom) > 1) return true;
	return std::any_of(links_[atom].begin(), links_[atom].end(), [&](std::size_t link) {
		const std::size_t other = bonds_[link].Other(atom);
		if (bonds_[link].Multiple()) return false;
		return trigonal_[other] || (elements_[other] == O && Count(other) == 2);
	});
}

const UffParameters * Perception::CarbonType(std::size_t atom) const {
	if (linear_[atom]) return FindUffType(C, "C_1");
	if (!trigonal_[atom]) return FindUffType(C, "C_3");
	return FindUffType(C, Conjugated(atom) ? "C_R" : "C_2");
}

const UffParameters * Perception::NitrogenType(std::size_t atom) const {
	if (linear_[atom]) return FindUffType(N, "N_1");
	if (!trigonal_[atom]) return FindUffType(N, "N_3");
	return FindUffType(N, Count(atom) == 3 || Conjugated(atom) ? "N_R" : "N_2");
}

const UffParameters * Perception::OxygenType(std::size_t atom) const {
	if (aromatic_[atom]) return FindUffType(O, "O_R");
	if (Count(atom) == 1) {
		const Link & link = bonds_[links_[atom][0]];
		const std::size_t other = link.Other(atom);
		if (elements_[other] == C && Count(other) == 1) return FindUffType(O, "O_1");
		if (link.Multiple() || sharesOxygens_[other] ||
			(elements_[other] == S && Count(other) > 2) ||
			(elements_[other] == P && Count(other) > 3))
			return FindUffType(O, "O_2");
		return FindUffType(O, "O_3");
	}
	const bool resonant =
		Count(atom) == 2 &&
		std::any_of(links_[atom].begin(), links_[atom].end(),
					[&](std::size_t link) { return trigonal_[bonds_[link].Other(atom)]; });
	return FindUffType(O, resonant ? "O_R" : "O_3");
}

const UffParameters * Perception::PhosphorusType(std::size_t atom) const {
	return FindUffType(P, Count(atom) > 3 ? "P_3+5" : "P_3+3");
}

const UffParameters * Perception::SulfurType(std::size_t atom) const {
	const std::size_t oxygens = static_cast<std::size_t>(TerminalOxygens(atom));
	if (aromatic_[atom]) return FindUffType(S, "S_R");
	if (Count(atom) > 4 || (Count(atom) == 4 && oxygens > 0)) return FindUffType(S, "S_3+6");
	// SO2 and SO3 are trigonal, which the types of their oxidation states are not.
	if ((Count(atom) == 1 && HasMultiple(atom)) || (oxygens > 1 && oxygens == Count(atom)))
		return FindUffType(S, "S_2");
	return FindUffType(S, Count(atom) > 2 ? "S_3+4" : "S_3+2");
}

const UffParameters * Perception::TypeOf(std::size_t atom) const {
	const int element = elements_[atom];
	const std::size_t count = Count(atom);
	switch (element) {
		case H:
			return FindUffType(H, count > 1 ? "H_b" : "H_");
		case B:
			return FindUffType(B, count > 3 ? "B_3" : "B_2");
		case C:
			return CarbonType(atom);
		case N:
			return NitrogenType(atom);
		case O:
			return OxygenType(atom);
		case P:
			return PhosphorusType(atom);
		case S:
			return SulfurType(atom);
		default:
			break;
	}
	// A few metals have a tetrahedral and an octahedral type.
	const UffParameters * type = FindUffTypeByGeometry(element, count > 4 ? '6' : '3');
	return type ? type : FirstUffType(element);
}

double Perception::OrderOf(const Link & link) const {
	if (link.aromatic) return 1.5;
	const std::size_t ends[2] = {link.atom1, link.atom2};
	for (int i = 0; i < 2; i++) {
		const std::size_t atom = ends[i], other = ends[1 - i];
		const bool terminalOxygen = IsTerminalOxygen(atom);
		if (terminalOxygen && sharesOxygens_[other]) return 1.0 + 1.0 / TerminalOxygens(other);
		if (terminalOxygen && ((elements_[other] == S && Count(other) > 2) ||
							   (elements_[other] == P && Count(other) > 3)))
			return 2.0;
		if (elements_[atom] == N && trigonal_[atom] && !link.Multiple() &&
			(Carbonyl(other) || Unassigned(other)))
			return 1.41;
	}
	if (Unassigned(link.atom1) && Unassigned(link.atom2)) return 1.5;
	if (!link.Multiple()) return 1.0;

	// Now an explicit double or triple bond, which the shapes of its ends may contradict
	int linearEnds = 0;
	for (std::size_t atom : ends) {
		const int element = elements_[atom];
		if (element == C || element == N) {
			if (!linear_[atom] && !trigonal_[atom]) return 1.0;
			if (linear_[atom]) linearEnds++;
		}
	}
	if (linearEnds == 2) {
		// Triple unless one of the ends has a second double bond, as in an allene
		for (std::size_t atom : ends)
			if (CountOrder(atom, BondOrder::kDoubleBond) +
					CountOrder(atom, BondOrder::kTripleBond) >
				1)
				return 2.0;
		return 3.0;
	}
	const bool carbonMonoxide = Count(link.atom1) == 1 && Count(link.atom2) == 1 &&
								linearEnds == 1 && link.order == BondOrder::kTripleBond;
	return carbonMonoxide ? 3.0 : 2.0;
}

UffTopology Perception::Run() {
	FindShapes();
	FindAromaticRings();
	UffTopology topology;
	topology.neighbours.resize(elements_.size());
	for (std::size_t i = 0; i < elements_.size(); i++) {
		topology.types.push_back(TypeOf(i));
		for (std::size_t link : links_[i])
			topology.neighbours[i].push_back({bonds_[link].Other(i), link});
	}
	for (const Link & link : bonds_)
		topology.bonds.push_back({link.atom1, link.atom2, OrderOf(link)});
	return topology;
}

} // namespace

UffTopology PerceiveUffTopology(const ::Frame & frame) { return Perception(frame).Run(); }

} // namespace mmp
