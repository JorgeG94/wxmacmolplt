/*
 * The fragmentation pipeline: molecules, cuts, groups, charges.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_fragmenter.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "Fragmenter.h"

#include "FragmenterBonds.h"
#include "FragmenterChemistry.h"
#include "FragmenterElements.h"
#include "FragmenterPartition.h"
#include "FragmenterRepair.h"
#include "FragmenterSets.h"
#include "FragmenterSpatial.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>

namespace mmp {

namespace {

using namespace fragmenter;

/// Share of the group bound that greedy grouping fills, the rest left for stragglers.
constexpr double kGroupFill = 0.9;
/// Size bounds tried on each side of the bisection's answer when a count is asked for.
constexpr int kSearchWindow = 16;
/// No structure is this wide, and the neighbour grid's arithmetic stays finite.
constexpr double kMaxCoordinate = 1.0e100;
/// No fragment or system has a charge or multiplicity near this, and sums of
/// such values stay far from overflow.
constexpr long kMaxStatedValue = 1000000;

struct Structure {
	const std::vector<int> & elements;
	const std::vector<Vec3> & positions;
	const BondGraph & graph;
	const Chemistry & chemistry;
};

/// "C4", the way the atom is shown: numbered from 1.
std::string AtomName(const std::vector<int> & elements, int atom) {
	return ElementSymbol(elements[atom]) + std::to_string(atom + 1);
}

/// The fragments of one choice of bounds.
struct Assembly {
	std::vector<int> fragment; ///< of each atom, from 0, numbered by each one's lowest atom
	int count = 0;
	int moleculesCut = 0;
	int moleculesCutCheapest = 0;
	int sharedCaps = 0;
};

/// Renumbers labels densely, in the order of each label's lowest atom.
int Renumber(std::vector<int> & label) {
	std::vector<int> renamed(*std::max_element(label.begin(), label.end()) + 1, -1);
	int count = 0;
	for (int & value : label) {
		if (renamed[value] < 0) renamed[value] = count++;
		value = renamed[value];
	}
	return count;
}

/// Number of groups that hold a single molecule.
int CountAlone(const Partition & partition) {
	std::vector<int> members(partition.count, 0);
	for (int part : partition.part) ++members[part];
	return static_cast<int>(std::count(members.begin(), members.end(), 1));
}

/**
 * Cuts and groups a structure for given bounds. The units, the atoms fixed
 * bonds join and no cut separates, are found once; the search for a wanted
 * count then assembles many times.
 */
class Assembler {
public:
	Assembler(const Structure & structure, const FragmenterOptions & options)
		: structure_(structure), graph_(structure.graph), options_(options) {
		FindUnits();
		BuildUnitGraph();
		if (options.groupAtoms > 0 || options.fragmentCount > 0) {
			contacts_ = NeighbourPairs(structure.positions, options.contactCutoff);
		}
	}

	/// A bound below this only makes the largest uncuttable unit oversized.
	int LargestUnit() const { return *std::max_element(unitWeight_.begin(), unitWeight_.end()); }

	/// Cuts every molecule above maxAtoms, then groups whole molecules up to groupAtoms.
	Assembly Assemble(int maxAtoms, int groupAtoms) const {
		Assembly assembly;
		const int molecules = graph_.moleculeCount;
		std::vector<int> moleculeAtoms(molecules, 0);
		std::vector<std::vector<int>> units(molecules);
		for (int u = 0; u < static_cast<int>(unitWeight_.size()); ++u) {
			moleculeAtoms[unitMolecule_[u]] += unitWeight_[u];
			units[unitMolecule_[u]].push_back(u);
		}

		std::vector<int> unitFragment(unitWeight_.size(), 0);
		std::vector<int> localOf(unitWeight_.size(), 0);
		std::vector<bool> whole(molecules);
		int total = 0;
		for (int m = 0; m < molecules; ++m) {
			whole[m] = maxAtoms <= 0 || moleculeAtoms[m] <= maxAtoms || units[m].size() == 1;
			if (whole[m]) {
				for (int u : units[m]) unitFragment[u] = total;
				++total;
				continue;
			}
			const BestPartition best = CutMolecule(units[m], localOf, maxAtoms);
			for (std::size_t k = 0; k < units[m].size(); ++k) {
				unitFragment[units[m][k]] = total + best.partition.part[k];
			}
			total += best.partition.count;
			++assembly.moleculesCut;
			if (best.exact) ++assembly.moleculesCutCheapest;
		}

		for (int unit : unitOf_) assembly.fragment.push_back(unitFragment[unit]);
		if (maxAtoms > 0) {
			const RepairResult repair = LimitCutsPerAtom(
				graph_, unitOf_, maxAtoms, assembly.fragment, options_.frozenOrbitals);
			assembly.sharedCaps = repair.atomsLeft;
			// A unit moved afterwards means the cut is no longer the one proved cheapest.
			if (repair.atomsMoved > 0) assembly.moleculesCutCheapest = 0;
		}
		if (groupAtoms > 0) GroupMolecules(groupAtoms, whole, moleculeAtoms, total, assembly);
		assembly.count = Renumber(assembly.fragment);
		return assembly;
	}

private:
	void FindUnits() {
		DisjointSets sets(graph_.AtomCount());
		for (int b = 0; b < graph_.BondCount(); ++b) {
			if (!structure_.chemistry.cutClass[b]) {
				sets.Merge(graph_.bonds[b][0], graph_.bonds[b][1]);
			}
		}
		int units = 0;
		unitOf_ = sets.Labels(units);
		unitWeight_.assign(units, 0);
		unitMolecule_.assign(units, 0);
		unitCentre_.assign(units, Vec3{0.0, 0.0, 0.0});
		for (int i = 0; i < graph_.AtomCount(); ++i) {
			const int u = unitOf_[i];
			++unitWeight_[u];
			unitMolecule_[u] = graph_.molecule[i];
			for (int c = 0; c < 3; ++c) unitCentre_[u][c] += structure_.positions[i][c];
		}
		for (int u = 0; u < units; ++u) {
			for (int c = 0; c < 3; ++c) unitCentre_[u][c] /= static_cast<double>(unitWeight_[u]);
		}
	}

	/// The graph whose nodes are units and whose edges are the cuttable bonds,
	/// a value being the summed cost of the bonds between two units.
	void BuildUnitGraph() {
		std::vector<Edge> edges;
		for (int b = 0; b < graph_.BondCount(); ++b) {
			const auto & cutClass = structure_.chemistry.cutClass[b];
			if (!cutClass) continue;
			const int a = unitOf_[graph_.bonds[b][0]];
			const int c = unitOf_[graph_.bonds[b][1]];
			// A cuttable bond inside one unit closes a ring of fixed bonds:
			// cutting it separates nothing.
			if (a == c) continue;
			const double cost = static_cast<double>(CutCostOf(*cutClass));
			edges.push_back({a, c, cost});
			edges.push_back({c, a, cost});
		}
		unitGraph_ = BuildSparseGraph(static_cast<int>(unitWeight_.size()), edges);
	}

	BestPartition CutMolecule(const std::vector<int> & units, std::vector<int> & localOf,
							  int maxAtoms) const {
		const int local = static_cast<int>(units.size());
		for (int k = 0; k < local; ++k) localOf[units[k]] = k;
		std::vector<Edge> edges;
		std::vector<int> weight;
		std::vector<Vec3> centre;
		for (int k = 0; k < local; ++k) {
			const int u = units[k];
			weight.push_back(unitWeight_[u]);
			centre.push_back(unitCentre_[u]);
			for (int p = unitGraph_.rowStart[u]; p < unitGraph_.rowStart[u + 1]; ++p) {
				edges.push_back({k, localOf[unitGraph_.column[p]], unitGraph_.value[p]});
			}
		}
		return PartitionGraph(BuildSparseGraph(local, edges), weight, maxAtoms, &centre);
	}

	/// Merges uncut molecules that touch, closest first, into groups within the bound.
	void GroupMolecules(int groupAtoms, const std::vector<bool> & whole,
						const std::vector<int> & moleculeAtoms, int total,
						Assembly & assembly) const {
		std::vector<int> nodeOf(graph_.moleculeCount, -1);
		std::vector<int> weight;
		for (int m = 0; m < graph_.moleculeCount; ++m) {
			if (whole[m] && moleculeAtoms[m] <= groupAtoms) {
				nodeOf[m] = static_cast<int>(weight.size());
				weight.push_back(moleculeAtoms[m]);
			}
		}
		if (weight.size() < 2) return;

		std::vector<Edge> edges;
		for (const NeighbourPair & contact : contacts_) {
			const int a = nodeOf[graph_.molecule[contact.first]];
			const int b = nodeOf[graph_.molecule[contact.second]];
			if (a < 0 || b < 0 || a == b) continue;
			// A contact counts for more the closer it is.
			const double value = 1000.0 * (1.0 - contact.distance / options_.contactCutoff);
			edges.push_back({a, b, value});
			edges.push_back({b, a, value});
		}
		const SparseGraph contacts = BuildSparseGraph(static_cast<int>(weight.size()), edges);
		// Grouped two ways, and the better kept. Filled to the bound, a
		// molecule whose neighbours are all taken is left by itself. Filled
		// short of it, with such stragglers then let into a group beside them,
		// there are fewer of those where a group holds many molecules, and
		// more where it holds few, since every group gives up a place. Fewer
		// molecules left alone wins, then fewer groups.
		Partition full = PartitionGreedy(contacts, weight, groupAtoms);
		const int shortBound =
			std::max(1, static_cast<int>(kGroupFill * static_cast<double>(groupAtoms)));
		Partition shortFilled = PartitionGreedy(contacts, weight, shortBound);
		AbsorbSmall(contacts, weight, groupAtoms, shortFilled);
		const int aloneShort = CountAlone(shortFilled);
		const int aloneFull = CountAlone(full);
		const Partition & chosen =
			aloneShort < aloneFull || (aloneShort == aloneFull && shortFilled.count < full.count)
				? shortFilled
				: full;

		// Grouped molecules take labels past every existing one; the caller renumbers.
		for (int v = 0; v < graph_.AtomCount(); ++v) {
			const int node = nodeOf[graph_.molecule[v]];
			if (node >= 0) assembly.fragment[v] = total + chosen.part[node];
		}
	}

	const Structure & structure_;
	const BondGraph & graph_;
	const FragmenterOptions & options_;
	std::vector<int> unitOf_, unitWeight_, unitMolecule_;
	std::vector<Vec3> unitCentre_;
	SparseGraph unitGraph_;
	std::vector<NeighbourPair> contacts_;
};

/**
 * The size bound that gives as many fragments as possible without passing the
 * count wanted. Bisection finds roughly where the count falls to it; the count
 * is not monotone in the bound, and at some bounds an atom is left with two cut
 * bonds, so the bounds around that point are then tried one by one and the
 * best kept: no atom with two cuts, the most fragments not above the count, and
 * of those the smallest bound.
 */
int BoundForCount(const Assembler & assembler, int atoms, long wanted) {
	const int floor = assembler.LargestUnit();
	int lo = floor;
	int hi = std::max(floor, atoms);
	while (lo < hi) {
		const int mid = lo + (hi - lo) / 2;
		if (assembler.Assemble(mid, mid).count <= wanted) {
			hi = mid;
		} else {
			lo = mid + 1;
		}
	}
	int best = 0;
	int bestCount = 0;
	for (int bound = std::max(floor, lo - kSearchWindow);
		 bound <= std::min(atoms, lo + kSearchWindow); ++bound) {
		const Assembly trial = assembler.Assemble(bound, bound);
		if (trial.sharedCaps > 0 || trial.count > wanted) continue;
		if (trial.count > bestCount) {
			bestCount = trial.count;
			best = bound;
		}
	}
	// Nothing in the window qualifies: molecules that touch nothing keep the
	// count above what was asked. The whole system as the bound is then the
	// most that can be done.
	return best != 0 ? best : std::max(floor, atoms);
}

/// Gives every fragment its atoms, charge and multiplicity, or refuses.
class Finisher {
public:
	Finisher(const Structure & structure, const FragmenterOptions & options,
			 const Assembly & assembly, FragmenterResult & result)
		: structure_(structure), graph_(structure.graph), options_(options), assembly_(assembly),
		  result_(result), report_(result.report), atoms_(assembly.count),
		  charge_(assembly.count, 0), multiplicity_(assembly.count, 1),
		  electrons_(assembly.count, 0), unknown_(assembly.count, false) {}

	void Run(long maxAtomsUsed, long groupAtomsUsed) {
		SumAtoms();
		CountCuts();
		CountOversized(maxAtomsUsed, groupAtomsUsed);
		ApplyStatedCharges();
		SettleCharges();
		if (options_.frozenOrbitals && assembly_.count < 2) {
			Refuse(FragmenterRefusal::SingleFragment,
				   "The structure ends as one fragment, and a fragment molecular orbital "
				   "expansion needs two; lower the size bound or run it unfragmented.");
		}
		if (assembly_.sharedCaps > 0) {
			Refuse(FragmenterRefusal::SharedCaps,
				   std::to_string(assembly_.sharedCaps) +
					   " atoms are left with a cut too many or too close to another; raise the "
					   "size bound.");
		}
		SetMultiplicities();
		Write();
	}

private:
	[[noreturn]] static void Refuse(FragmenterRefusal refusal, const std::string & what) {
		throw FragmenterError(refusal, what);
	}

	int FirstAtom(int fragment) const {
		return static_cast<int>(
			std::find(assembly_.fragment.begin(), assembly_.fragment.end(), fragment) -
			assembly_.fragment.begin());
	}

	/// "fragment 2 (holding C5)".
	std::string Describe(int fragment) const {
		return "fragment " + std::to_string(fragment + 1) + " (holding atom " +
			   AtomName(structure_.elements, FirstAtom(fragment)) + ")";
	}

	void SumAtoms() {
		for (int i = 0; i < graph_.AtomCount(); ++i) {
			const int f = assembly_.fragment[i];
			++atoms_[f];
			charge_[f] += structure_.chemistry.formalCharge[i];
			electrons_[f] += structure_.elements[i];
			if (!structure_.chemistry.octetApplies[i]) unknown_[f] = true;
		}
	}

	void CountCuts() {
		for (int b = 0; b < graph_.BondCount(); ++b) {
			const int i = graph_.bonds[b][0];
			const int j = graph_.bonds[b][1];
			if (assembly_.fragment[i] == assembly_.fragment[j]) continue;
			// Only a cuttable bond can join two fragments.
			const CutClass cutClass = structure_.chemistry.cutClass[b].value();
			result_.fragmentation.listedBonds.emplace_back(i, j);
			result_.cutClasses.push_back(cutClass);
			++report_.cutsByClass[static_cast<std::size_t>(cutClass)];
			report_.cutCost += CutCostOf(cutClass);
			// Each end of a cut bond is closed with a hydrogen, one electron more.
			++electrons_[assembly_.fragment[i]];
			++electrons_[assembly_.fragment[j]];
			// The detached end of a cut is its four-coordinate atom, and where
			// both are, the lower-numbered one: metalquicha's own default,
			// written out so that the two programs cannot disagree about a
			// neighbour.
			if (options_.frozenOrbitals) {
				result_.detachedAtoms.push_back(graph_.Degree(j) == 4 && graph_.Degree(i) != 4 ? j
																							   : i);
			}
		}
	}

	/**
	 * A fragment of several whole molecules is a group, and answers to the
	 * group bound; any other answers to the size bound. Where a fragment count
	 * was asked for, the bound was the search's own and nobody's limit.
	 */
	void CountOversized(long maxAtomsUsed, long groupAtomsUsed) {
		if (maxAtomsUsed <= 0 || report_.wantedFragments != 0) return;
		std::vector<int> firstMolecule(assembly_.count, -1);
		std::vector<bool> isGroup(assembly_.count, false);
		for (int i = 0; i < graph_.AtomCount(); ++i) {
			const int f = assembly_.fragment[i];
			if (firstMolecule[f] < 0) firstMolecule[f] = graph_.molecule[i];
			if (graph_.molecule[i] != firstMolecule[f]) isGroup[f] = true;
		}
		for (int f = 0; f < assembly_.count; ++f) {
			const long bound = isGroup[f] ? std::max(groupAtomsUsed, maxAtomsUsed) : maxAtomsUsed;
			if (atoms_[f] > bound) ++report_.oversizedFragments;
		}
	}

	/// A charge the user states settles its fragment, whatever the count said.
	void ApplyStatedCharges() {
		std::vector<bool> given(assembly_.count, false);
		for (const StatedValue & stated : options_.fragmentCharges) {
			const int f = FragmentOfStated(stated, "charge");
			if (given[f] && charge_[f] != stated.value) {
				Refuse(FragmenterRefusal::ConflictingCharges,
					   "The " + Describe(f) + " is given two charges, " +
						   std::to_string(charge_[f]) + " and " + std::to_string(stated.value) +
						   "; a stated charge is that of the whole fragment holding the atom.");
			}
			charge_[f] = stated.value;
			given[f] = true;
			unknown_[f] = false;
		}
	}

	int FragmentOfStated(const StatedValue & stated, const char * what) const {
		if (stated.atom < 0 || stated.atom >= graph_.AtomCount()) {
			// Numbered from 1, except where adding would overflow.
			const long shown =
				stated.atom < std::numeric_limits<long>::max() ? stated.atom + 1 : stated.atom;
			Refuse(FragmenterRefusal::NoSuchAtom, std::string("A stated fragment ") + what +
													  " names atom " + std::to_string(shown) +
													  ", which does not exist.");
		}
		return assembly_.fragment[stated.atom];
	}

	/**
	 * Where the octet count does not apply, one fragment can take whatever
	 * charge the rest leave over; with more than one there is no telling how to
	 * share it.
	 */
	void SettleCharges() {
		long long known = 0;
		int unknowns = 0;
		int last = 0;
		for (int f = 0; f < assembly_.count; ++f) {
			if (unknown_[f]) {
				++unknowns;
				last = f;
			} else {
				known += charge_[f];
			}
		}
		const long long total = options_.totalCharge.value_or(0);
		if (unknowns > 1) RefuseUnknownCharges(unknowns);
		if (unknowns == 1) {
			// Taken by difference, this fragment absorbs any error in the
			// others and in the total. A total that was never stated is not a
			// basis for it.
			if (!options_.totalCharge) {
				Refuse(FragmenterRefusal::ChargeNotGiven,
					   "The charge of " + Describe(last) +
						   " cannot be told from the geometry; state the charge of the system "
						   "(the other fragments add up to " +
						   std::to_string(known) + "), or that of this fragment.");
			}
			charge_[last] = static_cast<long>(total - known);
			report_.chargeByDifference = last;
			report_.chargeOfTheRest = static_cast<long>(known);
		} else if (known != total) {
			Refuse(FragmenterRefusal::ChargeMismatch,
				   "The formal charges found add up to " + std::to_string(known) +
					   " but the system charge is " + std::to_string(total) +
					   "; one of the two is wrong." + ChargedAtoms());
		}
	}

	[[noreturn]] void RefuseUnknownCharges(int unknowns) const {
		std::string list;
		for (int f = 0; f < assembly_.count; ++f) {
			if (!unknown_[f]) continue;
			if (!list.empty()) list += ", ";
			list += AtomName(structure_.elements, FirstAtom(f));
		}
		Refuse(FragmenterRefusal::UnknownCharges,
			   std::to_string(unknowns) +
				   " fragments hold a transition metal, a multi-centre bond or another atom the "
				   "octet count cannot place, so their charges cannot be told from the geometry "
				   "and are not guessed; state the charge of all but one (their first atoms: " +
				   list + ").");
	}

	/// The atoms the Lewis structure left charged, as far as fits in a message.
	std::string ChargedAtoms() const {
		constexpr int kListed = 12;
		std::string list;
		int charged = 0;
		for (int i = 0; i < graph_.AtomCount(); ++i) {
			const int q = structure_.chemistry.formalCharge[i];
			if (q == 0 || ++charged > kListed) continue;
			list += (list.empty() ? " Atoms given a charge: " : ", ") +
					AtomName(structure_.elements, i) + (q > 0 ? " (+" : " (") + std::to_string(q) +
					")";
		}
		if (charged > kListed) list += " and " + std::to_string(charged - kListed) + " more";
		return list.empty() ? list : list + ".";
	}

	void SetMultiplicities() {
		std::vector<bool> stated(assembly_.count, false);
		for (const StatedValue & value : options_.fragmentMultiplicities) {
			const int f = FragmentOfStated(value, "multiplicity");
			const long long electrons = electrons_[f] - charge_[f];
			if (value.value < 1 || value.value - 1 > electrons ||
				(electrons + value.value) % 2 == 0) {
				Refuse(FragmenterRefusal::ImpossibleMultiplicity,
					   "Multiplicity " + std::to_string(value.value) + " is impossible for " +
						   Describe(f) + " with " + std::to_string(electrons) + " electrons.");
			}
			multiplicity_[f] = value.value;
			stated[f] = true;
		}
		for (int f = 0; f < assembly_.count; ++f) {
			if (stated[f]) continue;
			if ((electrons_[f] - charge_[f]) % 2 == 0) {
				// An even count says nothing about the spin of a metal centre or of O2.
				if (MayBeOpenShell(f)) ++report_.assumedSinglets;
				continue;
			}
			if (!options_.allowOpenShell) {
				Refuse(FragmenterRefusal::OddElectrons,
					   "The " + Describe(f) + " has an odd number of electrons at charge " +
						   std::to_string(charge_[f]) +
						   "; allow open shells to make it a doublet, or state its charge if that "
						   "one is wrong.");
			}
			multiplicity_[f] = 2;
		}
	}

	/// Whether a fragment holds a transition metal or is an O2 molecule.
	bool MayBeOpenShell(int fragment) const {
		int oxygens = 0;
		for (int atom = 0; atom < graph_.AtomCount(); ++atom) {
			if (assembly_.fragment[atom] != fragment) continue;
			const int z = structure_.elements[atom];
			if (IsMetal(z) && !IsIonicMetal(z)) return true;
			if (z == 8) ++oxygens;
		}
		return atoms_[fragment] == 2 && oxygens == 2;
	}

	void Write() {
		auto & fragments = result_.fragmentation.fragments;
		fragments.resize(assembly_.count);
		for (int f = 0; f < assembly_.count; ++f) {
			fragments[f].atoms.reserve(atoms_[f]);
			fragments[f].charge = static_cast<long>(charge_[f]);
			fragments[f].multiplicity = multiplicity_[f];
		}
		for (int i = 0; i < graph_.AtomCount(); ++i) {
			fragments[assembly_.fragment[i]].atoms.push_back(i);
		}
		result_.fragmentation.hydrogenCaps = !options_.frozenOrbitals;
	}

	const Structure & structure_;
	const BondGraph & graph_;
	const FragmenterOptions & options_;
	const Assembly & assembly_;
	FragmenterResult & result_;
	FragmenterReport & report_;
	std::vector<int> atoms_;
	std::vector<long long> charge_;
	std::vector<long> multiplicity_;
	std::vector<long long> electrons_;
	std::vector<bool> unknown_;
};

bool WithinStatedLimit(long value) { return value >= -kMaxStatedValue && value <= kMaxStatedValue; }

void CheckStatedValues(const FragmenterOptions & options) {
	bool usable = WithinStatedLimit(options.totalCharge.value_or(0));
	for (const auto * values : {&options.fragmentCharges, &options.fragmentMultiplicities}) {
		for (const StatedValue & stated : *values) usable &= WithinStatedLimit(stated.value);
	}
	if (!usable) {
		throw FragmenterError(FragmenterRefusal::InvalidOption,
							  "A stated charge or multiplicity must be between -" +
								  std::to_string(kMaxStatedValue) + " and " +
								  std::to_string(kMaxStatedValue) + ".");
	}
}

void CheckInput(const std::vector<int> & atomicNumbers,
				const std::vector<std::array<double, 3>> & positions,
				const FragmenterOptions & options) {
	if (options.maxAtoms < 0 || options.fragmentCount < 0 || options.groupAtoms < 0 ||
		!(options.contactCutoff > 0.0 && std::isfinite(options.contactCutoff)) ||
		!(options.bondScale > 0.0 && std::isfinite(options.bondScale))) {
		throw FragmenterError(FragmenterRefusal::InvalidOption,
							  "The size bounds and the fragment count must not be negative, and "
							  "the contact distance and bond scale must be positive.");
	}
	CheckStatedValues(options);
	// Half of int's range, so that sums of two sizes still fit.
	if (atomicNumbers.empty() || atomicNumbers.size() != positions.size() ||
		atomicNumbers.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 2)) {
		throw FragmenterError(FragmenterRefusal::InvalidInput,
							  "There is no structure to fragment.");
	}
	for (std::size_t i = 0; i < positions.size(); ++i) {
		for (double x : positions[i]) {
			if (!(std::fabs(x) <= kMaxCoordinate)) {
				throw FragmenterError(FragmenterRefusal::BadCoordinate,
									  "Atom " + std::to_string(i + 1) +
										  " has a coordinate that is not a usable number.");
			}
		}
		if (atomicNumbers[i] < 1 || atomicNumbers[i] > kMaxAtomicNumber) {
			throw FragmenterError(FragmenterRefusal::UnknownElement,
								  "Atom " + std::to_string(i + 1) +
									  " is not an element from hydrogen to radon.");
		}
	}
}

int ClampToInt(long value) {
	return static_cast<int>(std::min<long long>(value, std::numeric_limits<int>::max()));
}

} // namespace

FragmenterResult FragmentStructure(const std::vector<int> & atomicNumbers,
								   const std::vector<std::array<double, 3>> & positions,
								   const FragmenterOptions & options) {
	CheckInput(atomicNumbers, positions, options);
	const BondGraph graph = BuildBondGraph(atomicNumbers, positions, options.bondScale);
	const Chemistry chemistry = AssignChemistry(atomicNumbers, positions, graph,
												{options.allowPolarCuts, options.frozenOrbitals});
	if (options.fragmentCount > 0 && (options.maxAtoms > 0 || options.groupAtoms > 0)) {
		throw FragmenterError(FragmenterRefusal::FragmentCountWithSize,
							  "A fragment count sets the size bound and the grouping itself; give "
							  "it without a maximum fragment size or a group size.");
	}
	const Structure structure{atomicNumbers, positions, graph, chemistry};
	const Assembler assembler(structure, options);

	FragmenterResult result;
	int maxAtoms = ClampToInt(options.maxAtoms);
	int groupAtoms = ClampToInt(options.groupAtoms);
	if (options.fragmentCount > 0) {
		maxAtoms = groupAtoms = BoundForCount(assembler, graph.AtomCount(), options.fragmentCount);
		result.report.wantedFragments = options.fragmentCount;
	}
	const Assembly assembly = assembler.Assemble(maxAtoms, groupAtoms);

	FragmenterReport & report = result.report;
	report.moleculeCount = graph.moleculeCount;
	report.bondCount = graph.BondCount();
	report.cuttableBondCount = static_cast<long>(
		std::count_if(chemistry.cutClass.begin(), chemistry.cutClass.end(),
					  [](const std::optional<CutClass> & c) { return c.has_value(); }));
	report.formalCharges.assign(chemistry.formalCharge.begin(), chemistry.formalCharge.end());
	report.maxAtomsUsed = maxAtoms;
	report.moleculesCut = assembly.moleculesCut;
	report.moleculesCutCheapest = assembly.moleculesCutCheapest;
	Finisher(structure, options, assembly, result).Run(maxAtoms, groupAtoms);
	return result;
}

} // namespace mmp
