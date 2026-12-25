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

#include <string>

namespace mmp {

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

} // namespace mmp

#endif
