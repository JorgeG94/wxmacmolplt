/*
 * The Lewis structure, the formal charges it implies, and the cuttable bonds.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_bonding.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "FragmenterChemistry.h"

#include "FragmenterElements.h"

#include <algorithm>
#include <cstddef>
#include <initializer_list>

namespace mmp {
namespace fragmenter {

namespace {

/// Cosine of 150 degrees: a two-coordinate atom opened wider than that is taken as linear.
constexpr double kLinearCosine = -0.866;
/// A carbon-carbon bond in a ring of at most this many atoms is fixed.
constexpr int kSmallRing = 8;
/// A bond carries at most a triple.
constexpr int kMaxPiPerBond = 2;

bool IsOneOf(int z, std::initializer_list<int> elements) {
	return std::find(elements.begin(), elements.end(), z) != elements.end();
}

/**
 * How many pi bonds an atom needs to reach its normal valence, and how many it
 * can hold.
 *
 * The capacity exceeds the deficiency by one for an atom with a lone pair to
 * give: an amide nitrogen, the nitrogen of a nitro group. A two-coordinate
 * nitrogen gives its pair only when it is linear, as in an azide or an
 * isocyanide; bent, as in pyridine, an azolate or nitrite, it keeps it.
 */
struct PiRoom {
	int deficiency = 0;
	int capacity = 0;
};

PiRoom PiRoomOf(int z, int neighbours, bool linear) {
	int normal = 0;
	bool donor = false;
	switch (z) {
		case 6:
			normal = 4;
			break;
		case 7:
			normal = 3;
			donor = true;
			break;
		case 8:
		case 16:
			normal = 2;
			donor = true;
			break;
		case 15:
			normal = 3;
			break;
		default:
			break;
	}
	PiRoom room;
	room.deficiency = std::max(0, normal - neighbours);
	room.capacity = room.deficiency;
	if (z == 7 && neighbours == 2 && !linear) donor = false;
	if (donor && neighbours <= normal) ++room.capacity;
	return room;
}

/**
 * Places as many pi bonds as the deficient atoms can take, by augmenting paths.
 *
 * A pi bond needs a deficient atom at one end at least, and each atom holds no
 * more than its capacity. The count is the largest that uses the fewest lone
 * pairs. The search ignores blossoms, as the Fortran's does, so on an odd ring
 * it can stop one pi bond short.
 */
class PiMatching {
public:
	PiMatching(const std::vector<int> & elements, const BondGraph & graph,
			   const std::vector<PiRoom> & room)
		: elements_(elements), graph_(graph), room_(room), piBonds_(graph.AtomCount(), 0),
		  order_(graph.BondCount(), 0), limit_(graph.AtomCount(), 0),
		  visited_(graph.AtomCount(), 0), oxideNitrogen_(graph.AtomCount(), false) {}

	std::vector<int> Solve() && {
		PairDeficientAtoms();
		PairOxideNitrogens();
		return std::move(piBonds_);
	}

private:
	int Atoms() const { return graph_.AtomCount(); }

	void PairDeficientAtoms() {
		// Deficient atoms pair with each other first. Only an atom still short
		// after that draws on a neighbour's lone pair, which is what keeps an
		// aromatic ring from being written as a set of iminium ions.
		for (int phase = 1; phase <= 2; ++phase) {
			for (int i = 0; i < Atoms(); ++i) {
				limit_[i] = phase == 1 ? room_[i].deficiency : room_[i].capacity;
			}
			// Three passes. Carbons pair with carbons; then carbons with
			// anything; then the other atoms. A search never takes a pi bond
			// away from an atom that has one, so whatever must stay short is an
			// oxygen or a nitrogen, which can carry the charge, and not a
			// carbon: phenoxide keeps its ring, and in pyridine N-oxide the
			// ring carbon takes the nitrogen's pair while the oxygen stays
			// negative.
			for (int pass = 1; pass <= 3; ++pass) {
				carbonOnly_ = pass == 1 && phase == 1;
				if (pass == 1 && phase == 2) continue;
				for (int i = 0; i < Atoms(); ++i) {
					if ((pass < 3) != (elements_[i] == 6)) continue;
					while (piBonds_[i] < room_[i].deficiency) {
						if (!Augment(i)) break;
						++piBonds_[i];
						// A carbon accepts one lone pair and no more: a carbene
						// between two nitrogens is not a dication.
						if (phase == 2 && elements_[i] == 6) break;
					}
				}
			}
		}
	}

	/**
	 * Two N-oxide nitrogens joined through a conjugated carbon skeleton, as in
	 * pyrazine or bipyridine dioxide: the carbons can all pair among
	 * themselves, which would leave two negative oxygens and nothing positive.
	 * Each such nitrogen gives its pair along a path to the other.
	 */
	void PairOxideNitrogens() {
		for (int i = 0; i < Atoms(); ++i) {
			oxideNitrogen_[i] =
				elements_[i] == 7 && graph_.Degree(i) == 3 && piBonds_[i] == 0 && HasShortOxygen(i);
			limit_[i] = room_[i].capacity;
		}
		carbonOnly_ = false;
		endsAnywhere_ = false;
		for (int i = 0; i < Atoms(); ++i) {
			if (!oxideNitrogen_[i] || piBonds_[i] > 0) continue;
			if (Augment(i)) ++piBonds_[i];
		}
	}

	/// Whether atom carries a terminal oxygen still short of a pi bond.
	bool HasShortOxygen(int atom) const {
		for (const Neighbour & n : graph_.Neighbours(atom)) {
			if (elements_[n.atom] == 8 && graph_.Degree(n.atom) == 1 &&
				piBonds_[n.atom] < room_[n.atom].deficiency) {
				return true;
			}
		}
		return false;
	}

	/// One level of the search: the atom wanting a pi bond, and which pi bond
	/// of which of its neighbours is being tried.
	struct Step {
		int atom;
		int first;  ///< position among the neighbours of atom
		int second; ///< among those of that neighbour; -1 before it is entered
	};

	/**
	 * Gives atom one more pi bond, rearranging the others if need be. On
	 * success a bond at atom has gained a pi bond and the atom at the far end
	 * of the rearrangement has had its count raised; the caller raises the
	 * count of atom itself. The stack is explicit: a path can be as long as
	 * the molecule.
	 */
	bool Augment(int atom) {
		++epoch_;
		path_.clear();
		if (Enter(atom)) return true;
		while (!path_.empty()) {
			const int third = NextToTry(path_.back());
			if (third < 0) {
				path_.pop_back();
			} else if (Enter(third)) {
				TakeAlong();
				return true;
			}
		}
		return false;
	}

	/// Ends the path at a neighbour of atom with room, or pushes atom to be searched.
	bool Enter(int atom) {
		visited_[atom] = epoch_;
		// First an atom with room, so a rearrangement happens only when needed.
		for (const Neighbour & n : graph_.Neighbours(atom)) {
			if (Visited(n.atom) || !MayHoldPi(atom, n.atom, n.bond)) continue;
			if (piBonds_[n.atom] < limit_[n.atom] && (endsAnywhere_ || oxideNitrogen_[n.atom])) {
				++order_[n.bond];
				++piBonds_[n.atom];
				return true;
			}
		}
		path_.push_back({atom, 0, -1});
		return false;
	}

	/// Moves step on to the next atom that would have to find another pi bond, or -1.
	int NextToTry(Step & step) {
		while (step.first < graph_.Degree(step.atom)) {
			const Neighbour other = graph_.Neighbours(step.atom)[step.first];
			if (step.second < 0) {
				if (Visited(other.atom) || !MayHoldPi(step.atom, other.atom, other.bond)) {
					++step.first;
					continue;
				}
				visited_[other.atom] = epoch_;
				step.second = 0;
			}
			while (step.second < graph_.Degree(other.atom)) {
				const Neighbour third = graph_.Neighbours(other.atom)[step.second++];
				if (Visited(third.atom) || order_[third.bond] == 0) continue;
				return third.atom;
			}
			++step.first;
			step.second = -1;
		}
		return -1;
	}

	/// Along the path found, each atom takes the pi bond its neighbour had.
	void TakeAlong() {
		for (std::size_t k = path_.size(); k-- > 0;) {
			const Step & step = path_[k];
			const Neighbour other = graph_.Neighbours(step.atom)[step.first];
			const Neighbour third = graph_.Neighbours(other.atom)[step.second - 1];
			--order_[third.bond];
			++order_[other.bond];
		}
	}

	bool Visited(int atom) const { return visited_[atom] == epoch_; }

	/// Whether bond b between atoms a and c can take one more pi bond.
	bool MayHoldPi(int a, int c, int b) const {
		bool ok = limit_[a] > 0 && limit_[c] > 0 && order_[b] < kMaxPiPerBond &&
				  (room_[a].deficiency > 0 || room_[c].deficiency > 0);
		if (carbonOnly_) ok = ok && elements_[a] == 6 && elements_[c] == 6;
		// A lone pair goes to a carbon freely. Between two other atoms it goes
		// only where a known group is written that way; otherwise the atom left
		// short keeps a negative charge, as the oxygen of nitrite, of a
		// peroxide or of a hydroxamate does.
		if (ok && elements_[a] != 6 && elements_[c] != 6 &&
			!(room_[a].deficiency > 0 && room_[c].deficiency > 0)) {
			ok = room_[a].deficiency > 0 ? GivesToHeteroatom(c, a) : GivesToHeteroatom(a, c);
		}
		return ok;
	}

	/**
	 * Whether the saturated atom donor may share its lone pair with the
	 * heteroatom taker. Yes for the centre of a nitro group, of ozone or of
	 * sulfur dioxide: an atom with two or more terminal oxygens or sulfurs.
	 * Yes for a three-coordinate nitrogen towards an atom that is not terminal,
	 * as in an azoxy group. No towards a terminal atom otherwise: an N-oxide
	 * oxygen stays negative.
	 */
	bool GivesToHeteroatom(int donor, int taker) const {
		int terminal = 0;
		for (const Neighbour & n : graph_.Neighbours(donor)) {
			if ((elements_[n.atom] == 8 || elements_[n.atom] == 16) && graph_.Degree(n.atom) == 1) {
				++terminal;
			}
		}
		return terminal >= 2 ||
			   (elements_[donor] == 7 && graph_.Degree(donor) == 3 && graph_.Degree(taker) >= 2);
	}

	const std::vector<int> & elements_;
	const BondGraph & graph_;
	const std::vector<PiRoom> & room_;
	std::vector<int> piBonds_;
	std::vector<int> order_; ///< pi bonds on each bond
	std::vector<int> limit_; ///< pi bonds each atom may hold in this phase
	std::vector<int> visited_;
	std::vector<bool> oxideNitrogen_;
	std::vector<Step> path_;
	int epoch_ = 0;
	bool carbonOnly_ = false;
	bool endsAnywhere_ = true;
};

/// Whether atom has exactly two neighbours and they lie on a line through it.
bool IsLinear(const std::vector<Vec3> & positions, const BondGraph & graph, int atom) {
	if (graph.Degree(atom) != 2) return false;
	const Vec3 u = Difference(positions[graph.Neighbours(atom)[0].atom], positions[atom]);
	const Vec3 v = Difference(positions[graph.Neighbours(atom)[1].atom], positions[atom]);
	return Dot(u, v) < kLinearCosine * Norm(u) * Norm(v);
}

/// What the rules below ask about.
struct Molecules {
	const std::vector<int> & elements;
	const BondGraph & graph;
	const std::vector<PiRoom> & room;
	const std::vector<int> & piBonds;

	/**
	 * Whether atom is a carbon left short of a pi partner whose charge the
	 * count cannot tell. A terminal carbon short of one is read as carrying a
	 * lone pair, which is right for cyanide, an isocyanide and carbon
	 * monoxide. So is a three-coordinate carbon beside a four-coordinate
	 * nitrogen or phosphorus, or a sulfur with three or four neighbours: an
	 * ylide. Any other is a cation, an anion or a radical.
	 */
	bool ShortCarbon(int atom) const {
		if (elements[atom] != 6 || piBonds[atom] >= room[atom].deficiency ||
			graph.Degree(atom) == 1) {
			return false;
		}
		if (graph.Degree(atom) != 3) return true;
		for (const Neighbour & n : graph.Neighbours(atom)) {
			if ((elements[n.atom] == 7 || elements[n.atom] == 15) && graph.Degree(n.atom) == 4) {
				return false;
			}
			if (elements[n.atom] == 16 && graph.Degree(n.atom) >= 3) return false;
		}
		return true;
	}

	/**
	 * Whether the count fails at atom: a hypervalent halogen or noble gas, or
	 * sulfur in SO3. A halogen or noble gas with several neighbours is counted
	 * correctly when they are all terminal oxygens, as in perchlorate or XeO4,
	 * and not otherwise: triiodide, XeF2 and ClF3 share electrons over three
	 * centres.
	 */
	bool BeyondOctet(int atom) const {
		int terminalOxygens = 0;
		for (const Neighbour & n : graph.Neighbours(atom)) {
			if (elements[n.atom] == 8 && graph.Degree(n.atom) == 1) ++terminalOxygens;
		}
		const int z = elements[atom];
		if (z == 16) return graph.Degree(atom) == 3 && terminalOxygens == 3;
		return IsOneOf(z, {9, 17, 35, 53, 85, 2, 10, 18, 36, 54, 86}) && graph.Degree(atom) >= 2 &&
			   terminalOxygens < graph.Degree(atom);
	}

	void CountCharges(Chemistry & chemistry) const {
		const int atoms = graph.AtomCount();
		chemistry.formalCharge.assign(atoms, 0);
		chemistry.octetApplies.assign(atoms, true);
		for (int i = 0; i < atoms; ++i) {
			const int z = elements[i];
			const int neighbours = graph.Degree(i);
			if (IsIonicMetal(z)) {
				chemistry.formalCharge[i] = IsOneOf(z, {3, 11, 19, 37, 55}) ? 1 : 2;
			} else if (IsMetal(z) || (z == 1 && neighbours != 1) ||
					   (z >= 5 && z <= 9 && neighbours > 4) || ShortCarbon(i) || BeyondOctet(i)) {
				// A count of electron pairs has no answer here: a multi-centre
				// bond (a bridging hydrogen, a five-coordinate carbon); a lone
				// hydrogen; a two- or three-coordinate carbon short of a pi
				// partner, which is a cation, an anion or a radical alike; a
				// halogen or noble gas with several neighbours that are not all
				// oxygens; sulfur with three oxygens and nothing else, which is
				// SO3 and sulfite alike.
				chemistry.octetApplies[i] = false;
			} else {
				// Electrons the atom wants around it: a duet for H and He, a
				// sextet for three-coordinate B and Al, otherwise an octet or,
				// past four neighbours, a pair per bond.
				int need;
				if (z <= 2) {
					need = 2;
				} else if ((z == 5 || z == 13) && neighbours <= 3) {
					need = 6;
				} else {
					need = std::max(8, 2 * neighbours);
				}
				chemistry.formalCharge[i] = ValenceElectrons(z) - need + neighbours + piBonds[i];
			}
		}
	}

	int HeavyNeighbours(int atom) const {
		int heavy = 0;
		for (const Neighbour & n : graph.Neighbours(atom)) {
			if (elements[n.atom] != 1) ++heavy;
		}
		return heavy;
	}

	/// Whether an atom has exactly the neighbours of its normal, neutral valence
	/// and no pi bond, present or missing.
	bool Saturated(int atom) const {
		if (piBonds[atom] > 0 || room[atom].deficiency > 0) return false;
		switch (elements[atom]) {
			case 6:
			case 14:
				return graph.Degree(atom) == 4;
			case 7:
				return graph.Degree(atom) == 3;
			case 8:
			case 16:
				return graph.Degree(atom) == 2;
			default:
				return false;
		}
	}

	bool Unsaturated(int atom) const { return piBonds[atom] > 0 || room[atom].deficiency > 0; }

	/**
	 * Whether alpha carries a nitrogen and carbonyl is an amide carbon. That is
	 * the alpha carbon to carbonyl bond of a peptide, and not the bond to a
	 * side-chain amide, whose sp3 carbon has no nitrogen.
	 */
	bool IsBackbone(int alpha, int carbonyl) const {
		bool alphaNitrogen = false;
		bool amideNitrogen = false;
		bool amideOxygen = false;
		for (const Neighbour & n : graph.Neighbours(alpha)) {
			if (elements[n.atom] == 7) alphaNitrogen = true;
		}
		for (const Neighbour & n : graph.Neighbours(carbonyl)) {
			if (elements[n.atom] == 7) amideNitrogen = true;
			if (elements[n.atom] == 8 && graph.Degree(n.atom) == 1) amideOxygen = true;
		}
		return alphaNitrogen && amideNitrogen && amideOxygen;
	}
};

/// Breadth-first search for a small ring through a bond, touching only its
/// surroundings: the marks are reused from call to call.
class SmallRings {
public:
	explicit SmallRings(const BondGraph & graph) : graph_(graph), seen_(graph.AtomCount(), 0) {}

	/// Whether bonded atoms i and j share a ring of at most kSmallRing atoms.
	bool Contains(int i, int j) {
		++epoch_;
		queue_.assign(1, {i, 0});
		seen_[i] = epoch_;
		// Not along the bond itself; j within kSmallRing - 1 steps closes a
		// ring that small.
		for (std::size_t head = 0; head < queue_.size(); ++head) {
			const int u = queue_[head].atom;
			const int depth = queue_[head].depth;
			if (depth >= kSmallRing - 1) continue;
			for (const Neighbour & n : graph_.Neighbours(u)) {
				if (u == i && n.atom == j) continue;
				if (n.atom == j) return true;
				if (seen_[n.atom] == epoch_) continue;
				seen_[n.atom] = epoch_;
				queue_.push_back({n.atom, depth + 1});
			}
		}
		return false;
	}

private:
	struct Reached {
		int atom;
		int depth;
	};

	const BondGraph & graph_;
	std::vector<int> seen_;
	std::vector<Reached> queue_;
	int epoch_ = 0;
};

/// The class of a bond: a cuttable one only when it matches a named pattern.
std::optional<CutClass> Classify(const Molecules & molecules, SmallRings & rings, int bond) {
	const std::vector<int> & elements = molecules.elements;
	int i = molecules.graph.bonds[bond][0];
	int j = molecules.graph.bonds[bond][1];
	// The lighter element first.
	if (elements[i] > elements[j]) std::swap(i, j);
	const int zi = elements[i];
	const int zj = elements[j];

	// An atom whose only other neighbours are hydrogens has nothing to be a
	// fragment with: cutting it off leaves a hydroxyl or a methyl by itself.
	if (molecules.HeavyNeighbours(i) < 2 || molecules.HeavyNeighbours(j) < 2) return std::nullopt;

	const bool saturatedI = molecules.Saturated(i);
	const bool saturatedJ = molecules.Saturated(j);

	if (zi == 6 && zj == 6) {
		std::optional<CutClass> found;
		if (saturatedI && saturatedJ) {
			found = CutClass::CarbonSp3;
		} else if (saturatedI && molecules.Unsaturated(j) && molecules.graph.Degree(j) == 3) {
			found = molecules.IsBackbone(i, j) ? CutClass::PeptideBackbone
											   : CutClass::CarbonUnsaturated;
		} else if (saturatedJ && molecules.Unsaturated(i) && molecules.graph.Degree(i) == 3) {
			found = molecules.IsBackbone(j, i) ? CutClass::PeptideBackbone
											   : CutClass::CarbonUnsaturated;
		}
		if (found && rings.Contains(i, j)) return std::nullopt;
		return found;
	}
	if (!saturatedI || !saturatedJ) return std::nullopt;
	if (zi == 6 && (zj == 7 || zj == 8 || zj == 16)) {
		if (rings.Contains(i, j)) return std::nullopt;
		return CutClass::CarbonHetero;
	}
	if (zi == 6 && zj == 14) return CutClass::SiliconCarbon;
	if (zi == 8 && zj == 14) return CutClass::SiliconOxygen;
	if (zi == 14 && zj == 14) return CutClass::SiliconSilicon;
	return std::nullopt;
}

} // namespace

int CutCostOf(CutClass cutClass) {
	switch (cutClass) {
		case CutClass::CarbonSp3:
			return 1000;
		case CutClass::CarbonUnsaturated:
			return 1500;
		case CutClass::SiliconOxygen:
			return 2000;
		case CutClass::SiliconCarbon:
			return 1500;
		case CutClass::SiliconSilicon:
			return 1000;
		case CutClass::CarbonHetero:
			return 3000;
		case CutClass::PeptideBackbone:
			return 500;
	}
	return 0;
}

Chemistry AssignChemistry(const std::vector<int> & elements, const std::vector<Vec3> & positions,
						  const BondGraph & graph, const ChemistryOptions & options) {
	std::vector<PiRoom> room(graph.AtomCount());
	for (int i = 0; i < graph.AtomCount(); ++i) {
		room[i] = PiRoomOf(elements[i], graph.Degree(i), IsLinear(positions, graph, i));
	}
	Chemistry chemistry;
	chemistry.piBonds = PiMatching(elements, graph, room).Solve();
	const Molecules molecules{elements, graph, room, chemistry.piBonds};
	molecules.CountCharges(chemistry);

	const std::vector<bool> inRing =
		options.frozenOrbitals ? RingBonds(graph) : std::vector<bool>();
	SmallRings smallRings(graph);
	chemistry.cutClass.reserve(graph.BondCount());
	for (int b = 0; b < graph.BondCount(); ++b) {
		std::optional<CutClass> found = Classify(molecules, smallRings, b);
		if (found == CutClass::CarbonHetero && !options.allowPolarCuts) found.reset();
		if (options.frozenOrbitals) {
			// A frozen orbital needs an sp3 carbon to detach, and metalquicha
			// refuses a cut on any bond whose atoms are joined another way.
			if (found != CutClass::CarbonSp3 && found != CutClass::CarbonUnsaturated &&
				found != CutClass::PeptideBackbone) {
				found.reset();
			}
			if (inRing[b]) found.reset();
		}
		chemistry.cutClass.push_back(found);
	}
	return chemistry;
}

} // namespace fragmenter

const char * CutClassName(CutClass cutClass) {
	switch (cutClass) {
		case CutClass::CarbonSp3:
			return "C(sp3)-C(sp3)";
		case CutClass::CarbonUnsaturated:
			return "C(sp3)-C(unsaturated)";
		case CutClass::SiliconOxygen:
			return "Si-O";
		case CutClass::SiliconCarbon:
			return "Si-C(sp3)";
		case CutClass::SiliconSilicon:
			return "Si-Si";
		case CutClass::CarbonHetero:
			return "C(sp3)-N/O/S";
		case CutClass::PeptideBackbone:
			return "peptide C(alpha)-C(=O)";
	}
	return "fixed";
}

} // namespace mmp
