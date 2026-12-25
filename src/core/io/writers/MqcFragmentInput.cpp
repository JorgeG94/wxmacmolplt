/*
 * The rules are those of metalquicha 919ec4d: mqc_validate.f90 (the partition),
 * mqc_fragment_capabilities.f90 (FMO) and the check_*_support routines of
 * mqc_config_adapter.f90.
 */

#include "MqcFragmentInput.h"

#include <algorithm>
#include <cstddef>

namespace mmp::input {

namespace {

using Json = nlohmann::ordered_json;

const long kHighestLevel = 10; ///< MAX_MBE_LEVEL

/// Whether the fragments were cut for frozen orbitals. metalquicha finds those
/// cuts itself, so a deck need not list them.
bool FrozenOrbitalCuts(const Fragmentation & fragments) { return !fragments.hydrogenCaps; }

bool Overlap(const FragmentMembership & membership) {
	return std::any_of(membership.begin(), membership.end(),
					   [](const std::vector<long> & holders) { return holders.size() > 1; });
}

/// Whether the list of cut bonds may be missing: a deck for frozen orbitals
/// need not have one.
bool CutsUnknown(const Fragmentation & fragments) {
	return FrozenOrbitalCuts(fragments) && fragments.listedBonds.empty();
}

/// The atoms, charges and spins of the fragments against the molecule's.
void CheckPartition(const ProgramInput & input, const InputGeometry & geometry,
					const FragmentMembership & membership, Issues & issues) {
	const std::string again = " Make the fragments again.";
	const std::vector<Fragment> & fragments = geometry.fragments.fragments;
	const auto alone =
		std::find_if(membership.begin(), membership.end(),
					 [](const std::vector<long> & holders) { return holders.empty(); });
	if (alone != membership.end())
		issues.Block("Atom " + std::to_string(alone - membership.begin() + 1) +
					 " is in no fragment." + again);

	// Each cut bond gives the fragment at either end one electron of its cap.
	std::vector<long long> electrons(fragments.size(), 0);
	for (std::size_t f = 0; f < fragments.size(); f++) {
		for (long atom : fragments[f].atoms)
			electrons[f] += geometry.elements[static_cast<std::size_t>(atom)];
		electrons[f] -= fragments[f].charge;
	}
	for (const AtomPair & bond : geometry.fragments.listedBonds) {
		const std::vector<long> & a = membership[static_cast<std::size_t>(bond.first)];
		const std::vector<long> & b = membership[static_cast<std::size_t>(bond.second)];
		for (long f : a)
			if (std::find(b.begin(), b.end(), f) == b.end())
				electrons[static_cast<std::size_t>(f)]++;
		for (long f : b)
			if (std::find(a.begin(), a.end(), f) == a.end())
				electrons[static_cast<std::size_t>(f)]++;
	}
	for (std::size_t f = 0; f < fragments.size() && !CutsUnknown(geometry.fragments); f++) {
		const long long unpaired = fragments[f].multiplicity - 1;
		if (unpaired >= 0 && unpaired <= electrons[f] && (electrons[f] - unpaired) % 2 == 0)
			continue;
		issues.Block("Fragment " + std::to_string(f + 1) + " cannot have charge " +
					 std::to_string(fragments[f].charge) + " and multiplicity " +
					 std::to_string(fragments[f].multiplicity) + "." + again);
		break; // the others are likely wrong for the same reason
	}

	// An atom of several fragments counts more than once.
	if (Overlap(membership)) return;
	long charge = 0;
	long multiplicity = 1;
	for (const Fragment & fragment : fragments) {
		charge += fragment.charge;
		multiplicity += fragment.multiplicity - 1;
	}
	if (charge != input.charge)
		issues.Block("The fragments' charges add up to " + std::to_string(charge) +
					 ", not to the charge " + std::to_string(input.charge) +
					 ". Change the charge, or make the fragments again.");
	if (multiplicity != input.multiplicity)
		issues.Block("The fragments' unpaired electrons add up to multiplicity " +
					 std::to_string(multiplicity) +
					 ", which is how metalquicha couples them, not " +
					 std::to_string(input.multiplicity) +
					 ". Change the multiplicity, or make the fragments again.");
}

void CheckFmo(const ProgramInput & input, const InputGeometry & geometry, bool overlap,
			  Issues & issues) {
	const Fragmentation & fragments = geometry.fragments;
	if (overlap)
		issues.Block("FMO needs fragments that share no atoms. Use the many-body expansion.");
	if (fragments.fragments.size() < 2) issues.Block("FMO needs at least two fragments.");
	if (fragments.hydrogenCaps && !fragments.listedBonds.empty())
		issues.Block("These fragments were cut for hydrogen caps. For FMO make them again with "
					 "frozen orbitals, or use the many-body expansion.");
	const bool mp2 = input.method == InputMethod::Mp2 || input.method == InputMethod::RiMp2;
	if ((!IsScfMethod(input.method) && !mp2) || UsedFunctional(input).doubleHybrid)
		issues.Block("FMO runs Hartree-Fock, DFT without double hybrids, MP2 or RI-MP2. Change "
					 "the method or use the many-body expansion.");
	if (mp2 && FrozenOrbitalCuts(fragments))
		issues.Block("FMO with cut bonds runs Hartree-Fock or DFT only. Change the method.");
	if (input.task != InputTask::Energy)
		issues.Block("FMO computes energies only. Choose Energy or use the many-body expansion.");
	if (std::any_of(fragments.fragments.begin(), fragments.fragments.end(),
					[](const Fragment & fragment) { return fragment.multiplicity != 1; }))
		issues.Block("FMO needs closed-shell fragments. Use the many-body expansion.");
	// The fragment solver reads neither, and would run without a word.
	if (input.solvation.model != InputSolvation::None)
		issues.Block("FMO does not work with solvation. Turn solvation off.");
	if (UsesEcp(input, geometry))
		issues.Block("FMO does not work with an effective core potential. Use a basis without "
					 "one or the many-body expansion.");
}

void CheckFragmentProperties(const ProgramInput & input, bool overlap, Issues & issues) {
	const ProgramInput::Properties & asked = input.properties;
	const bool fmo = input.fragments.expansion == FragmentExpansion::Fmo;
	const auto whole = [&issues](bool wanted, const std::string & name) {
		if (wanted)
			issues.Block(name + ": metalquicha reports none for a fragmented calculation. Turn "
								"it off or do not use the fragments.");
	};
	whole(input.excitedStates.enabled, "Excited states");
	whole(asked.spinSpinCoupling, "Spin-spin coupling");
	whole(asked.polarizability, "Polarizability");
	whole(asked.fukui, "Fukui indices");
	whole(asked.charges, "Atomic charges");
	whole(asked.naturalOrbitals, "Natural orbitals");
	whole(asked.intrinsicOrbitals, "Intrinsic orbitals");
	whole(asked.bondingAnalysis && asked.bondingEnergy, "Energy decomposition");
	whole(asked.bondingAnalysis && (asked.bondingMolden || asked.bondingCube),
		  "Orbital files (cube, Molden)");

	const auto expanded = [&](bool wanted, const std::string & name) {
		if (wanted && (fmo || overlap))
			issues.Block(name + ": only from the many-body expansion of fragments that share no "
								"atoms. Turn it off or do not use the fragments.");
	};
	expanded(asked.bondOrders, "Bond orders");
	expanded(asked.bondingAnalysis, "Bonding analysis");
	expanded(asked.raman, "Raman");
	if (asked.nmrShielding && (fmo || RunsFrequencies(input.task)))
		issues.Block("NMR shielding of fragments needs the many-body expansion and an Energy or "
					 "Gradient calculation. Turn it off or do not use the fragments.");
}

} // namespace

bool IsFragmented(const ProgramInput & input, const InputGeometry & geometry) {
	return input.program == InputProgram::Metalquicha && input.fragments.enabled &&
		   !geometry.fragments.Empty();
}

void CheckFragments(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	if (!IsFragmented(input, geometry)) return;
	if (!geometry.fragments.FitsAtoms(geometry.Atoms())) {
		issues.Block("The fragments do not fit the atoms. Make them again.");
		return;
	}
	const FragmentMembership membership = MembershipOf(geometry.fragments, geometry.Atoms());
	const bool overlap = Overlap(membership);
	CheckPartition(input, geometry, membership, issues);
	if (input.fragments.level < 1 || input.fragments.level > kHighestLevel)
		issues.Block("The number of fragments computed together must be between 1 and " +
					 std::to_string(kHighestLevel) + ".");
	if (input.fragments.expansion == FragmentExpansion::Fmo) {
		CheckFmo(input, geometry, overlap, issues);
	} else {
		if (CutsUnknown(geometry.fragments))
			issues.Block("These fragments do not say which bonds they cut, which hydrogen caps "
						 "need. Make them again with hydrogen caps, or use FMO.");
		if (input.solvation.model != InputSolvation::None)
			issues.Remark("Each fragment and group of fragments is computed in a solvent cavity of "
						  "its own, not in that of the whole molecule.");
	}
	CheckFragmentProperties(input, overlap, issues);
}

void AddFragments(const Fragmentation & fragments, Json & molecule) {
	if (!fragments.listedBonds.empty()) {
		Json bonds = Json::array();
		// metalquicha asks for an order and does not use it for the caps.
		for (const AtomPair & bond : fragments.listedBonds)
			bonds.push_back(Json::array({bond.first, bond.second, 1}));
		molecule["connectivity"] = bonds;
	}
	Json atoms = Json::array(), charges = Json::array(), multiplicities = Json::array();
	for (const Fragment & fragment : fragments.fragments) {
		atoms.push_back(fragment.atoms);
		charges.push_back(fragment.charge);
		multiplicities.push_back(fragment.multiplicity);
	}
	molecule["fragments"] = atoms;
	molecule["fragment_charges"] = charges;
	molecule["fragment_multiplicities"] = multiplicities;
}

Json FragmentationKeywords(const ProgramInput & input, const Fragmentation & fragments) {
	Json keywords = Json::object();
	if (input.fragments.expansion == FragmentExpansion::Fmo) {
		keywords["method"] = "fmo";
		// Which end of a cut is detached is left to metalquicha, whose choice is
		// the one the fragmenter makes.
		if (FrozenOrbitalCuts(fragments)) keywords["bond_breaking"] = "afo";
	} else {
		std::size_t atoms = 0;
		for (const Fragment & fragment : fragments.fragments)
			if (!fragment.atoms.empty())
				atoms = std::max(atoms, static_cast<std::size_t>(fragment.atoms.back()) + 1);
		keywords["method"] = Overlap(MembershipOf(fragments, atoms)) ? "gmbe" : "mbe";
		if (!fragments.listedBonds.empty()) keywords["bond_breaking"] = "caps";
	}
	keywords["level"] = input.fragments.level;
	return keywords;
}

} // namespace mmp::input
