#include "Fragmentation.h"

#include "CML.h"

#include <algorithm>
#include <iterator>
#include <map>

namespace mmp {

namespace {

bool AscendingWithoutRepeats(const std::vector<long> & values) {
	return std::adjacent_find(values.begin(), values.end(),
							  [](long a, long b) { return a >= b; }) == values.end();
}

AtomPair Ordered(long a, long b) { return a < b ? AtomPair(a, b) : AtomPair(b, a); }

/// Applies a renumbering to every index; one mapped below 0 is dropped.
template <class Renumber>
void Renumbered(Fragmentation & fragmentation, const Renumber & renumber) {
	for (Fragment & fragment : fragmentation.fragments) {
		std::vector<long> atoms;
		for (long atom : fragment.atoms) {
			const long to = renumber(atom);
			if (to >= 0) atoms.push_back(to);
		}
		std::sort(atoms.begin(), atoms.end());
		fragment.atoms = std::move(atoms);
	}
	std::vector<AtomPair> bonds;
	for (const AtomPair & bond : fragmentation.listedBonds) {
		const long first = renumber(bond.first), second = renumber(bond.second);
		if (first >= 0 && second >= 0) bonds.push_back(Ordered(first, second));
	}
	std::sort(bonds.begin(), bonds.end());
	fragmentation.listedBonds = std::move(bonds);
	fragmentation.fragments.erase(
		std::remove_if(fragmentation.fragments.begin(), fragmentation.fragments.end(),
					   [](const Fragment & fragment) { return fragment.atoms.empty(); }),
		fragmentation.fragments.end());
}

} // namespace

bool Fragmentation::FitsAtoms(std::size_t atoms) const {
	const long count = static_cast<long>(atoms);
	for (const Fragment & fragment : fragments)
		if (fragment.atoms.empty() || !AscendingWithoutRepeats(fragment.atoms) ||
			fragment.atoms.front() < 0 || fragment.atoms.back() >= count)
			return false;
	for (std::size_t i = 0; i < listedBonds.size(); i++) {
		const AtomPair & bond = listedBonds[i];
		if (bond.first < 0 || bond.first >= bond.second || bond.second >= count) return false;
		if (i && !(listedBonds[i - 1] < bond)) return false;
	}
	return true;
}

bool Fragmentation::IsListed(long atom1, long atom2) const {
	return std::binary_search(listedBonds.begin(), listedBonds.end(), Ordered(atom1, atom2));
}

void Fragmentation::InsertAtom(long index) {
	Renumbered(*this, [index](long atom) { return atom >= index ? atom + 1 : atom; });
}

void Fragmentation::DeleteAtom(long index) {
	Renumbered(*this, [index](long atom) {
		if (atom == index) return -1L;
		return atom > index ? atom - 1 : atom;
	});
}

void Fragmentation::MoveAtom(long from, long to) {
	Renumbered(*this, [from, to](long atom) {
		if (atom == from) return to;
		if (from < to && atom > from && atom <= to) return atom - 1;
		if (to < from && atom >= to && atom < from) return atom + 1;
		return atom;
	});
}

FragmentMembership MembershipOf(const Fragmentation & fragmentation, std::size_t atoms) {
	FragmentMembership membership(atoms);
	for (std::size_t i = 0; i < fragmentation.fragments.size(); i++)
		for (long atom : fragmentation.fragments[i].atoms)
			if (atom >= 0 && atom < static_cast<long>(atoms))
				membership[static_cast<std::size_t>(atom)].push_back(static_cast<long>(i));
	return membership;
}

bool IsCutBond(const FragmentMembership & membership, long atom1, long atom2, BondOrder order) {
	const long count = static_cast<long>(membership.size());
	if (order == BondOrder::kHydrogenBond || atom1 < 0 || atom2 < 0 || atom1 >= count ||
		atom2 >= count)
		return false;
	return membership[static_cast<std::size_t>(atom1)] !=
		   membership[static_cast<std::size_t>(atom2)];
}

std::vector<AtomPair> UnlistedCutBonds(const Fragmentation & fragmentation,
									   const FragmentMembership & membership,
									   const std::vector<Bond> & bonds) {
	std::vector<AtomPair> result;
	if (!fragmentation.hydrogenCaps) return result;
	for (const Bond & bond : bonds)
		if (IsCutBond(membership, bond.Atom1, bond.Atom2, bond.Order) &&
			!fragmentation.IsListed(bond.Atom1, bond.Atom2))
			result.push_back(Ordered(bond.Atom1, bond.Atom2));
	return result;
}

std::vector<long> CutBondCounts(const Fragmentation & fragmentation,
								const FragmentMembership & membership,
								const std::vector<Bond> & bonds) {
	std::vector<long> counts(fragmentation.fragments.size(), 0);
	std::vector<long> oneEnd;
	for (const Bond & bond : bonds) {
		if (!IsCutBond(membership, bond.Atom1, bond.Atom2, bond.Order)) continue;
		const std::vector<long> & a = membership[static_cast<std::size_t>(bond.Atom1)];
		const std::vector<long> & b = membership[static_cast<std::size_t>(bond.Atom2)];
		oneEnd.clear();
		std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(),
									  std::back_inserter(oneEnd));
		for (long fragment : oneEnd) counts[static_cast<std::size_t>(fragment)]++;
	}
	return counts;
}

std::vector<std::size_t> FragmentColorIndices(const Fragmentation & fragmentation,
											  const FragmentMembership & membership,
											  const std::vector<Bond> & bonds, std::size_t colors) {
	const std::size_t count = fragmentation.fragments.size();
	std::vector<std::size_t> result(count, 0);
	if (!colors) return result;
	std::vector<std::vector<long>> neighbors(count);
	for (const Bond & bond : bonds) {
		if (!IsCutBond(membership, bond.Atom1, bond.Atom2, bond.Order)) continue;
		for (long a : membership[static_cast<std::size_t>(bond.Atom1)])
			for (long b : membership[static_cast<std::size_t>(bond.Atom2)])
				if (a != b) {
					neighbors[static_cast<std::size_t>(a)].push_back(b);
					neighbors[static_cast<std::size_t>(b)].push_back(a);
				}
	}
	std::vector<bool> used(colors);
	for (std::size_t i = 0; i < count; i++) {
		std::fill(used.begin(), used.end(), false);
		for (long other : neighbors[i])
			if (other < static_cast<long>(i)) used[result[static_cast<std::size_t>(other)]] = true;
		result[i] = i % colors;
		for (std::size_t step = 0; step < colors; step++)
			if (!used[(i + step) % colors]) {
				result[i] = (i + step) % colors;
				break;
			}
	}
	return result;
}

std::vector<bool> UnionOfFragments(const Fragmentation & fragmentation, std::size_t atoms,
								   const std::vector<long> & picked) {
	std::vector<bool> inside(atoms, false);
	for (long index : picked) {
		if (index < 0 || index >= static_cast<long>(fragmentation.fragments.size())) continue;
		for (long atom : fragmentation.fragments[static_cast<std::size_t>(index)].atoms)
			if (atom >= 0 && atom < static_cast<long>(atoms))
				inside[static_cast<std::size_t>(atom)] = true;
	}
	return inside;
}

std::vector<FragmentCap> HydrogenCaps(const Fragmentation & fragmentation,
									  const FragmentMembership & membership,
									  const std::vector<long> & picked) {
	std::vector<FragmentCap> caps;
	if (!fragmentation.hydrogenCaps) return caps;
	const std::vector<bool> inside = UnionOfFragments(fragmentation, membership.size(), picked);
	for (const AtomPair & bond : fragmentation.listedBonds) {
		if (!IsCutBond(membership, bond.first, bond.second)) continue;
		const bool first = inside[static_cast<std::size_t>(bond.first)];
		const bool second = inside[static_cast<std::size_t>(bond.second)];
		if (first == second) continue;
		caps.push_back(first ? FragmentCap{bond.first, bond.second}
							 : FragmentCap{bond.second, bond.first});
	}
	return caps;
}

std::string HillFormula(const std::vector<int> & atomicNumbers) {
	std::map<std::string, long> counts; // alphabetical
	for (int number : atomicNumbers) counts[CML_TypetoName(static_cast<short>(number))]++;
	std::string formula;
	auto add = [&formula](const std::string & symbol, long count) {
		formula += symbol;
		if (count > 1) formula += std::to_string(count);
	};
	if (counts.count("C")) {
		add("C", counts["C"]);
		counts.erase("C");
		if (counts.count("H")) {
			add("H", counts["H"]);
			counts.erase("H");
		}
	}
	for (const auto & [symbol, count] : counts) add(symbol, count);
	return formula;
}

Fragmentation FragmentationFromIds(const std::vector<long> & ids) {
	std::map<long, Fragment> byId;
	for (std::size_t atom = 0; atom < ids.size(); atom++)
		if (ids[atom] >= 1) byId[ids[atom]].atoms.push_back(static_cast<long>(atom));
	Fragmentation fragmentation;
	for (auto & entry : byId) fragmentation.fragments.push_back(std::move(entry.second));
	return fragmentation;
}

} // namespace mmp
