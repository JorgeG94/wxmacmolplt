/*
 * Divides a structure into the fragments of a fragmented calculation: one per
 * molecule, groups of neighbouring molecules, or pieces of large molecules cut
 * at bonds that belong to a named class. Each fragment gets its charge from an
 * octet count over a Lewis structure. The same input always gives the same
 * fragments. The Fortran it is translated from is the reference: where the two
 * disagree, this code is wrong.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_fragmenter.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_H
#define MMP_FRAGMENTER_H

#include "CoreError.h"
#include "Fragmentation.h"

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace mmp {

/// A charge or multiplicity the user states for the fragment holding an atom.
struct StatedValue {
	long atom = 0; ///< counted from 0
	long value = 0;
};

struct FragmenterOptions {
	long maxAtoms = 0;      ///< largest fragment in atoms; 0 cuts no bond
	long fragmentCount = 0; ///< wanted number of fragments, instead of maxAtoms and groupAtoms
	long groupAtoms = 0;    ///< merge whole molecules into groups of at most this many atoms
	/// Charge of the whole system; zero when not given. A fragment whose charge
	/// cannot be told takes it by difference only from a total that was given.
	std::optional<long> totalCharge;
	double contactCutoff = 4.0; ///< Angstrom; molecules closer than this are neighbours
	double bondScale = 1.25;    ///< bonded below this multiple of the summed covalent radii
	/// Partition for adjusted frozen orbitals and not for hydrogen caps.
	bool frozenOrbitals = false;
	bool allowOpenShell = false; ///< make a fragment with an odd electron count a doublet
	bool allowPolarCuts = false; ///< also cut sp3 C-N, C-O and C-S bonds, at a higher cost
	std::vector<StatedValue> fragmentCharges;
	std::vector<StatedValue> fragmentMultiplicities;
};

/// The named classes of bond that may be cut.
enum class CutClass {
	CarbonSp3,         ///< between two four-coordinate carbons
	CarbonUnsaturated, ///< between a four-coordinate carbon and an unsaturated one
	SiliconOxygen,
	SiliconCarbon,
	SiliconSilicon,
	CarbonHetero,    ///< between a four-coordinate carbon and a saturated N, O or S
	PeptideBackbone, ///< between the alpha carbon of a peptide and its amide carbon
};
constexpr int kCutClassCount = 7;
/// "C(sp3)-C(sp3)", "Si-O" and so on.
const char * CutClassName(CutClass cutClass);

/// What was found on the way to the fragments, for a summary.
struct FragmenterReport {
	long moleculeCount = 0;
	long bondCount = 0;
	long cuttableBondCount = 0;
	std::vector<long> formalCharges; ///< of each atom; zero where the octet count does not apply
	long maxAtomsUsed = 0;           ///< the size bound in force, which a wanted count determines
	long wantedFragments = 0;
	long moleculesCut = 0;
	long moleculesCutCheapest = 0; ///< of those, cut provably at the lowest cost
	long oversizedFragments = 0;   ///< above the size bound
	std::array<long, kCutClassCount> cutsByClass{};
	long long cutCost = 0; ///< in thousandths
	/// Fragments written as singlets that may not be: a transition metal, or O2.
	long assumedSinglets = 0;
	/// The fragment whose charge was set from the total, and the sum of the others.
	std::optional<long> chargeByDifference;
	long chargeOfTheRest = 0;
};

struct FragmenterResult {
	/// listedBonds are the cut bonds; hydrogenCaps is false for frozen orbitals.
	Fragmentation fragmentation;
	std::vector<CutClass> cutClasses; ///< parallel to listedBonds
	/// With frozen orbitals the detached end of each cut bond, parallel to
	/// listedBonds; empty otherwise.
	std::vector<long> detachedAtoms;
	FragmenterReport report;
};

enum class FragmenterRefusal {
	InvalidInput, ///< no atoms, or elements and positions that do not match
	InvalidOption,
	UnknownElement,
	BadCoordinate,
	CoincidentAtoms,
	FragmentCountWithSize, ///< a wanted count together with a size or group bound
	NoSuchAtom,            ///< a stated value names an atom that does not exist
	ConflictingCharges,
	UnknownCharges, ///< more than one fragment whose charge cannot be told
	ChargeNotGiven, ///< one would be taken by difference from a total nobody stated
	ChargeMismatch, ///< the formal charges do not add up to the total
	SingleFragment, ///< frozen orbitals need two fragments
	SharedCaps,     ///< an atom is left with a cut too many
	ImpossibleMultiplicity,
	OddElectrons,
};

/// The structure or the options were refused; what() is a sentence for the
/// user, with atoms and fragments numbered from 1.
class FragmenterError : public Error {
public:
	FragmenterError(FragmenterRefusal refusal, const std::string & what)
		: Error(what), refusal_(refusal) {}
	FragmenterRefusal Refusal() const { return refusal_; }

private:
	FragmenterRefusal refusal_;
};

/// Positions are in Angstrom. Throws FragmenterError.
FragmenterResult FragmentStructure(const std::vector<int> & atomicNumbers,
								   const std::vector<std::array<double, 3>> & positions,
								   const FragmenterOptions & options);

} // namespace mmp

#endif
