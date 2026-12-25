/*
 * terco's TOML input with its xyz file, and what terco refuses.
 */

#include "ProgramInputDetail.h"

#include "nlohmann/json.hpp"

#include <algorithm>
#include <iomanip>
#include <locale>
#include <sstream>
#include <vector>

namespace mmp::input {

namespace {

/// A TOML basic string. JSON's escapes are all valid in one; DEL also needs one.
std::string Quoted(const std::string & text) {
	std::string quoted =
		nlohmann::json(text).dump(-1, ' ', false, nlohmann::json::error_handler_t::replace);
	for (std::size_t at = quoted.find('\x7f'); at != std::string::npos;
		 at = quoted.find('\x7f', at))
		quoted.replace(at, 1, "\\u007F");
	return quoted;
}

/*
 * Whether terco runs this molecule in the basis with Cartesian functions: a
 * named set stored that way, and no atom with a shell tagged "gto_spherical"
 * (one such atom makes the whole basis spherical).
 *
 * Checked by script against terco's basis_sets/<name>.json for every name
 * accepted here: only sto-3g (Z 21-54) and 6-31g* and 6-31g** (Z 21-30) tag
 * shells spherical; 3-21g, 6-31g and the + and ++ sets tag none.
 */
bool StoredCartesian(const std::string & basis, const InputGeometry & geometry) {
	const std::string name = Lowercase(basis);
	const auto anyIn = [&geometry](int first, int last) {
		return std::any_of(
			geometry.elements.begin(), geometry.elements.end(),
			[first, last](int element) { return element >= first && element <= last; });
	};
	if (name == "sto-3g") return !anyIn(21, 54);
	if (name == "3-21g") return true;
	if ((name == "6-31g*" || name == "6-31g**") && anyIn(21, 30)) return false;
	if (name.compare(0, 4, "6-31") != 0) return false;
	std::size_t at = 4;
	while (at < name.size() && name[at] == '+' && at < 6) at++;
	if (at >= name.size() || name[at] != 'g') return false;
	const std::string stars = name.substr(at + 1);
	return stars.empty() || stars == "*" || stars == "**";
}

/// The name terco knows the functional by, when it spells it differently or
/// refuses it; nullptr when the name is fine or unknown.
const char * RefusedName(const std::string & functional) {
	struct Refusal {
		const char * name;
		const char * why;
	};
	static const Refusal refusals[] = {
		{"m06-l", "terco calls it m06l."},
		{"m06-2x", "terco calls it m062x."},
		{"cam-b3lyp", "terco does not have CAM-B3LYP."},
		{"camb3lyp", "terco does not have CAM-B3LYP."},
		{"b97m-v", "terco does not have B97M-V."},
		{"b97mv", "terco does not have B97M-V."},
		{"pbeh", "terco calls it pbe0."},
		{"r2scan01", "terco does not have r2SCAN01."},
		{"hse03", "terco does not have HSE03."},
		{"hse06", "terco does not have HSE06."},
		{"lcwpbe", "terco does not have LC-wPBE."},
		{"lrcwpbe", "terco does not have LRC-wPBE."},
		{"lrcwpbeh", "terco does not have LRC-wPBEh."},
		{"wb97xd", "terco does not have wB97X-D."},
		{"wb97xd3", "terco does not have wB97X-D3."},
	};
	const std::string name = Lowercase(functional);
	for (const Refusal & refusal : refusals)
		if (name == refusal.name) return refusal.why;
	return nullptr;
}

/// RI-MP2, a double hybrid or RI coupled cluster: a correlation step after the SCF.
bool HasCorrelationStep(const ProgramInput & input) {
	return IsCorrelated(input.method) || UsedFunctional(input).doubleHybrid;
}

void CheckExcitedStates(const ProgramInput & input, Issues & issues) {
	if (!input.excitedStates.enabled) return;
	const Functional functional = UsedFunctional(input);
	if (input.multiplicity != 1)
		issues.Block("terco computes excited states only for a closed shell (multiplicity 1).");
	if (!IsScfMethod(input.method))
		issues.Block("terco computes excited states only with Hartree-Fock or DFT, not with "
					 "correlated methods.");
	if (functional.doubleHybrid || functional.metaGga || functional.rangeSeparated ||
		functional.vv10)
		issues.Block("terco computes excited states only with Hartree-Fock or an LDA, GGA or "
					 "global hybrid GGA functional.");
	if (input.excitedStates.spin != ExcitedStateSpin::Singlet)
		issues.Block("terco computes singlet excited states only.");
	if (input.solvation.model != InputSolvation::None)
		issues.Block("terco cannot compute excited states in solvent. Turn solvation off.");
	if (RunsFrequencies(input.task)) issues.Block("terco has no excited-state frequencies.");
	if (input.scf.densityFitted && input.task != InputTask::Energy)
		issues.Block("Density-fitted excited states give energies only. Turn density fitting "
					 "off.");
}

void CheckPolarizability(const ProgramInput & input, const InputGeometry & geometry,
						 Issues & issues) {
	if (!input.properties.polarizability) return;
	const Functional functional = UsedFunctional(input);
	if (!IsScfMethod(input.method))
		issues.Block("terco computes polarizabilities only with Hartree-Fock or DFT.");
	if (functional.doubleHybrid || functional.rangeSeparated || functional.metaGga)
		issues.Block("terco has no polarizability for double hybrid, range-separated or "
					 "meta-GGA functionals.");
	if (input.scf.densityFitted)
		issues.Block("Polarizability does not work with density fitting. Turn one off.");
	if (input.solvation.model != InputSolvation::None)
		issues.Block("Polarizability does not work with solvation. Turn one off.");
	if (input.multiplicity != 1 && input.method != InputMethod::HartreeFock)
		issues.Block("terco computes open-shell polarizabilities only with Hartree-Fock.");
	if (!input.cartesianBasis && !StoredCartesian(input.basis, geometry))
		issues.Block("terco computes polarizabilities only with Cartesian functions: tick "
					 "Cartesian basis functions.");
}

void CheckEcp(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	if (!UsesEcp(input, geometry)) return;
	if (IsCoupledCluster(input.method))
		issues.Block("terco has no RI coupled cluster with an effective core potential. Use "
					 "another method or a basis without one.");
	else if (input.correlation.frozenCore && HasCorrelationStep(input))
		issues.Block("With an effective core potential terco cannot choose the frozen core. "
					 "Turn frozen core off.");
	if (input.excitedStates.enabled && (input.task == InputTask::Gradient || Optimizes(input.task)))
		issues.Block("terco has no excited-state gradient with an effective core potential. "
					 "Choose Energy.");
}

/*
 * The elements for which a basis set goes beyond the default terco build:
 * functions above d (TERCO_LMAX=2) for an orbital basis, above g
 * (TERCO_DF_LMAX_AUX=4) for a fitting basis (*fit).
 *
 * Generated by script from terco's basis_sets/<name>.json ('_st_' read as '*',
 * def2-ecp left out): the atomic numbers under "elements" whose largest
 * "angular_momentum" in "electron_shells" exceeds 2, or 4 for a name ending in
 * "fit", joined into ranges. Sets without such an element are not listed.
 */
struct HighShells {
	const char * basis;
	bool fitting;
	struct Range {
		int first, last; ///< atomic numbers; 0, 0 ends the list early
	} ranges[6];
};

// clang-format off
const HighShells kHighShells[] = {
	{"6-311++g(3df,3pd)", false, {{3, 18}}},
	{"6-31g(2df,p)", false, {{3, 18}}},
	{"6-31g*", false, {{21, 30}}},
	{"6-31g**", false, {{21, 30}}},
	{"aug-cc-pvdz", false, {{21, 30}}},
	{"aug-cc-pvqz-rifit", true, {{4, 10}, {12, 18}, {21, 36}}},
	{"aug-cc-pvqz", false, {{1, 18}, {21, 36}}},
	{"aug-cc-pvtz-rifit", true, {{21, 36}}},
	{"aug-cc-pvtz", false, {{3, 18}, {21, 36}}},
	{"cc-pvdz", false, {{21, 30}}},
	{"cc-pvqz-jkfit", true, {{5, 9}, {13, 17}, {31, 35}}},
	{"cc-pvqz-rifit", true, {{3, 18}, {21, 36}}},
	{"cc-pvqz", false, {{1, 18}, {20, 36}}},
	{"cc-pvtz-rifit", true, {{21, 36}}},
	{"cc-pvtz", false, {{3, 18}, {20, 36}}},
	{"def2-qzvp", false, {{1, 86}}},
	{"def2-qzvpd", false, {{1, 57}, {72, 86}}},
	{"def2-qzvpp-rifit", true, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 57}, {72, 86}}},
	{"def2-qzvpp", false, {{1, 86}}},
	{"def2-qzvppd-rifit", true, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 57}, {72, 86}}},
	{"def2-qzvppd", false, {{1, 57}, {72, 86}}},
	{"def2-sv(p)", false, {{54, 54}, {56, 56}, {58, 71}, {86, 86}}},
	{"def2-svp-rifit", true, {{21, 30}, {39, 48}, {54, 54}, {57, 57}, {72, 80}, {86, 86}}},
	{"def2-svp", false, {{21, 30}, {39, 48}, {54, 54}, {56, 80}, {86, 86}}},
	{"def2-svpd-rifit", true, {{21, 30}, {39, 48}, {54, 54}, {57, 57}, {72, 80}, {86, 86}}},
	{"def2-svpd", false, {{21, 30}, {39, 48}, {54, 54}, {56, 57}, {72, 80}, {86, 86}}},
	{"def2-tzvp-rifit", true, {{21, 36}, {39, 54}, {57, 57}, {72, 86}}},
	{"def2-tzvp", false, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 86}}},
	{"def2-tzvpd-rifit", true, {{21, 36}, {39, 54}, {57, 57}, {72, 86}}},
	{"def2-tzvpd", false, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 57}, {72, 86}}},
	{"def2-tzvpp-rifit", true, {{21, 36}, {39, 54}, {57, 57}, {72, 86}}},
	{"def2-tzvpp", false, {{5, 10}, {13, 18}, {21, 86}}},
	{"def2-tzvppd-rifit", true, {{21, 36}, {39, 54}, {57, 57}, {72, 86}}},
	{"def2-tzvppd", false, {{5, 10}, {13, 18}, {21, 57}, {72, 86}}},
	{"def2-universal-jfit", true, {{58, 71}}},
	{"def2-universal-jkfit", true, {{21, 36}, {39, 86}}},
};
// clang-format on

/*
 * The orbital basis sets with functions above f, the last that terco's
 * analytical Hessian has kernels for in any build (scripts/gen_hess.py).
 * Generated as kHighShells, for angular momenta above 3.
 */
// clang-format off
const HighShells kAboveF[] = {
	{"aug-cc-pvqz", false, {{3, 18}, {21, 36}}},
	{"aug-cc-pvtz", false, {{21, 30}}},
	{"cc-pvqz", false, {{3, 18}, {20, 36}}},
	{"cc-pvtz", false, {{21, 30}}},
	{"def2-qzvp", false, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 86}}},
	{"def2-qzvpd", false, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 57}, {72, 86}}},
	{"def2-qzvpp", false, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 86}}},
	{"def2-qzvppd", false, {{5, 10}, {13, 18}, {21, 36}, {39, 54}, {56, 57}, {72, 86}}},
	{"def2-svp", false, {{58, 71}}},
	{"def2-tzvp", false, {{58, 71}}},
	{"def2-tzvpp", false, {{21, 30}, {39, 48}, {57, 80}}},
	{"def2-tzvppd", false, {{21, 30}, {39, 48}, {57, 57}, {72, 80}}},
};
// clang-format on

/// The symbols, comma separated, of the molecule's elements in the table's
/// ranges of the basis; empty when there are none or the basis is not listed.
template <std::size_t N>
std::string ElementsBeyond(const HighShells (&table)[N], const std::string & basis, bool fitting,
						   const InputGeometry & geometry) {
	const std::string name = Lowercase(basis);
	std::string symbols;
	std::vector<int> seen;
	for (const HighShells & entry : table) {
		if (entry.fitting != fitting || name != entry.basis) continue;
		for (int element : geometry.elements) {
			if (std::find(seen.begin(), seen.end(), element) != seen.end()) continue;
			for (const HighShells::Range & range : entry.ranges) {
				if (element < range.first || element > range.last || !ElementSymbol(element))
					continue;
				seen.push_back(element);
				symbols += std::string(symbols.empty() ? "" : ", ") + ElementSymbol(element);
			}
		}
	}
	return symbols;
}

/// Basis sets beyond what the default terco build integrates.
void CheckAngularMomentum(const ProgramInput & input, const InputGeometry & geometry,
						  Issues & issues) {
	const std::string orbital = ElementsBeyond(kHighShells, input.basis, false, geometry);
	if (!orbital.empty())
		issues.Remark("The basis " + OneLine(input.basis) + " has f or higher functions for " +
					  orbital +
					  ". The default terco build stops at d functions; it needs a terco built "
					  "with a higher TERCO_LMAX.");
	const auto fit = [&geometry, &issues](const std::string & basis) {
		const std::string symbols = ElementsBeyond(kHighShells, basis, true, geometry);
		if (!symbols.empty())
			issues.Remark("The fitting basis " + OneLine(basis) + " goes beyond g functions for " +
						  symbols +
						  ". The default terco build has TERCO_DF_LMAX_AUX=4; it needs a terco "
						  "built with a higher value.");
	};
	if (HasCorrelationStep(input)) fit(input.correlation.fittingBasis);
	if (input.scf.densityFitted) fit(input.scf.fittingBasis);
}

/*
 * RI-MP2 and double hybrids with density fitting, beyond an energy: terco
 * corrupts its heap and aborts when a closed shell has more electrons than
 * basis functions (https://github.com/JorgeG94/terco/issues/376). Remove the
 * check and this table once that is fixed and released.
 *
 * Generated by script from terco's basis_sets/<name>.json ('_st_' read as '*'):
 * the orbital sets where some element has more electrons ("elements" less its
 * "ecp_electrons") than spherical functions, with all their elements. Each
 * "coefficients" column of a shell is one set of 2l+1 spherical or
 * (l+1)(l+2)/2 Cartesian functions, l from "angular_momentum" (one per column
 * in an sp shell). sphericalTag: a shell of the element is "gto_spherical".
 */
struct FunctionCounts {
	int first, last; ///< atomic numbers
	int spherical, cartesian;
	int coreElectrons; ///< replaced by the effective core potential
	bool sphericalTag;
};

struct CountedBasis {
	const char * basis;
	FunctionCounts rows[21]; ///< first == 0 ends the list early
};

// clang-format off
const CountedBasis kCountedBases[] = {
	{"3-21g",
	 {
		{1, 2, 2, 2, 0, false},
		{3, 10, 9, 9, 0, false},
		{11, 18, 13, 13, 0, false},
		{19, 20, 17, 17, 0, false},
		{21, 30, 27, 29, 0, false},
		{31, 36, 22, 23, 0, false},
		{37, 38, 26, 27, 0, false},
		{39, 48, 36, 39, 0, false},
		{49, 54, 31, 33, 0, false},
		{55, 55, 35, 37, 0, false},
	 }},
	{"6-31++g",
	 {
		{1, 2, 3, 3, 0, false},
		{3, 10, 13, 13, 0, false},
		{11, 18, 17, 17, 0, false},
	 }},
	{"6-31+g",
	 {
		{1, 2, 2, 2, 0, false},
		{3, 10, 13, 13, 0, false},
		{11, 18, 17, 17, 0, false},
	 }},
	{"6-31g",
	 {
		{1, 2, 2, 2, 0, false},
		{3, 10, 9, 9, 0, false},
		{11, 18, 13, 13, 0, false},
		{19, 36, 27, 29, 0, false},
	 }},
	{"6-31g*",
	 {
		{1, 2, 2, 2, 0, false},
		{3, 10, 14, 15, 0, false},
		{11, 18, 18, 19, 0, false},
		{19, 20, 32, 35, 0, false},
		{21, 30, 34, 39, 0, true},
		{31, 36, 32, 35, 0, false},
	 }},
	{"6-31g**",
	 {
		{1, 2, 5, 5, 0, false},
		{3, 10, 14, 15, 0, false},
		{11, 18, 18, 19, 0, false},
		{19, 20, 32, 35, 0, false},
		{21, 30, 34, 39, 0, true},
		{31, 36, 32, 35, 0, false},
	 }},
	{"cc-pvdz",
	 {
		{1, 2, 5, 5, 0, false},
		{3, 10, 14, 15, 0, true},
		{11, 18, 18, 19, 0, true},
		{20, 20, 27, 29, 0, true},
		{21, 30, 43, 49, 0, true},
		{31, 36, 27, 29, 0, true},
	 }},
	{"def2-sv(p)",
	 {
		{1, 1, 2, 2, 0, false},
		{2, 2, 5, 5, 0, false},
		{3, 4, 9, 9, 0, false},
		{5, 10, 14, 15, 0, true},
		{11, 11, 15, 16, 0, true},
		{12, 18, 18, 19, 0, true},
		{19, 30, 24, 26, 0, true},
		{31, 36, 32, 35, 0, true},
		{37, 37, 24, 26, 28, true},
		{38, 38, 23, 25, 28, true},
		{39, 48, 24, 26, 28, true},
		{49, 53, 26, 28, 28, true},
		{54, 54, 50, 59, 28, true},
		{55, 55, 24, 26, 46, true},
		{56, 56, 30, 35, 46, true},
		{57, 57, 25, 27, 46, true},
		{58, 67, 69, 82, 28, true},
		{68, 71, 72, 85, 28, true},
		{72, 80, 25, 27, 60, true},
		{81, 85, 26, 28, 60, true},
		{86, 86, 50, 59, 60, true},
	 }},
	{"def2-svp",
	 {
		{1, 2, 5, 5, 0, false},
		{3, 4, 9, 9, 0, false},
		{5, 10, 14, 15, 0, true},
		{11, 11, 15, 16, 0, true},
		{12, 18, 18, 19, 0, true},
		{19, 20, 24, 26, 0, true},
		{21, 30, 31, 36, 0, true},
		{31, 36, 32, 35, 0, true},
		{37, 37, 24, 26, 28, true},
		{38, 38, 23, 25, 28, true},
		{39, 48, 31, 36, 28, true},
		{49, 53, 26, 28, 28, true},
		{54, 54, 50, 59, 28, true},
		{55, 55, 24, 26, 46, true},
		{56, 56, 30, 35, 46, true},
		{57, 57, 32, 37, 46, true},
		{58, 67, 78, 97, 28, true},
		{68, 71, 81, 100, 28, true},
		{72, 80, 32, 37, 60, true},
		{81, 85, 26, 28, 60, true},
		{86, 86, 50, 59, 60, true},
	 }},
	{"sto-3g",
	 {
		{1, 2, 1, 1, 0, false},
		{3, 10, 5, 5, 0, false},
		{11, 18, 9, 9, 0, false},
		{19, 20, 13, 13, 0, false},
		{21, 36, 18, 19, 0, true},
		{37, 38, 22, 23, 0, true},
		{39, 54, 27, 29, 0, true},
	 }},
};
// clang-format on

/// Whether the basis is in the table and the molecule, a closed shell, has more
/// electrons than it has functions there. False when an element is not listed.
bool MoreElectronsThanFunctions(const ProgramInput & input, const InputGeometry & geometry) {
	const std::string name = Lowercase(input.basis);
	for (const CountedBasis & basis : kCountedBases) {
		if (name != basis.basis) continue;
		double electrons = -static_cast<double>(input.charge);
		long spherical = 0, cartesian = 0;
		bool tagged = false;
		for (int element : geometry.elements) {
			const FunctionCounts * found = nullptr;
			for (const FunctionCounts & row : basis.rows)
				if (row.first != 0 && element >= row.first && element <= row.last) found = &row;
			if (!found) return false;
			electrons += element - found->coreElectrons;
			spherical += found->spherical;
			cartesian += found->cartesian;
			tagged = tagged || found->sphericalTag;
		}
		// terco runs the whole basis spherical if any of its atoms' shells is.
		const long functions = tagged && !input.cartesianBasis ? spherical : cartesian;
		return electrons > static_cast<double>(functions);
	}
	return false;
}

/// What terco has no analytical Hessian for in a calculation that can have a
/// Hessian; "" when it has one. Asked for it anyway, terco stops, most often
/// only after the SCF (hessian_analytic_refusal in its trc_capi.F90).
std::string WithoutAnalyticalHessian(const ProgramInput & input, const InputGeometry & geometry) {
	if (input.scf.densityFitted && HasCorrelationStep(input))
		return "RI-MP2 and double hybrids with density fitting";
	const std::string symbols = ElementsBeyond(kAboveF, input.basis, false, geometry);
	if (!symbols.empty())
		return "functions above f, which " + OneLine(input.basis) + " has for " + symbols;
	// Their def2 potentials go up to h (basis_sets/def2-ecp.json), the others to f.
	if (UsesEcp(input, geometry) &&
		std::any_of(geometry.elements.begin(), geometry.elements.end(),
					[](int element) { return element >= 58 && element <= 71; }))
		return "the effective core potentials of Ce to Lu";
	return "";
}

/// What terco cannot do with the optimizer's settings.
void CheckOptimizer(const ProgramInput & input, Issues & issues) {
	if (!Optimizes(input.task)) return;
	const ProgramInput::Optimization & optimization = input.optimization;
	if (HoldsHessian(optimization) && optimization.initialHessian == InitialHessian::Program &&
		(IsCoupledCluster(input.method) || input.excitedStates.enabled))
		issues.Block("terco has no Hessian of its own to start this search with for coupled "
					 "cluster or excited states. Set the initial Hessian to DL-FIND's.");
	if (optimization.target == OptimizationTarget::Minimum &&
		(optimization.minimizer == Minimizer::Stochastic ||
		 optimization.minimizer == Minimizer::Genetic))
		issues.Remark("A global search can take thousands of gradients.");
	issues.Remark("Geometry optimization needs a terco built with DL-FIND.");
}

} // namespace

void CheckTerco(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	const InputMethod method = input.method;
	const bool energy = input.task == InputTask::Energy;
	const bool open = input.multiplicity != 1;
	const bool solvated = input.solvation.model != InputSolvation::None;
	const bool coupledCluster = IsCoupledCluster(method);
	const bool correlationStep = HasCorrelationStep(input);
	const Functional functional = UsedFunctional(input);

	if (!Offers(InputProgram::Terco, method))
		issues.Block("terco does not have this method. Choose HF, DFT, RI-MP2 or RI coupled "
					 "cluster.");
	if (method == InputMethod::Dft)
		if (const char * why = RefusedName(input.functional)) issues.Block(why);
	if (input.properties.nmrShielding) issues.Block("terco does not compute NMR shielding.");
	if (input.properties.spinSpinCoupling)
		issues.Block("terco does not compute spin-spin couplings.");
	if (input.properties.raman) issues.Block("terco does not compute Raman intensities.");

	if (correlationStep && open && !energy)
		issues.Block("terco computes only energies for open shells with RI-MP2, double hybrids "
					 "and RI coupled cluster.");
	if (coupledCluster && RunsFrequencies(input.task))
		issues.Block("terco has no coupled cluster frequencies.");
	if (solvated) {
		if (RunsFrequencies(input.task))
			issues.Block("terco has no frequencies in solvent. Turn solvation off.");
		if (correlationStep && !energy)
			issues.Block("terco computes only energies in solvent with RI-MP2, double hybrids "
						 "and RI coupled cluster.");
	}
	if (input.scf.densityFitted) {
		if (open) issues.Block("terco's density fitting needs a closed shell. Turn it off.");
		if (functional.rangeSeparated)
			issues.Block("terco's density fitting does not work with range-separated "
						 "functionals. Turn it off.");
		if (coupledCluster && !energy)
			issues.Block("With RI coupled cluster, density fitting gives energies only. Turn it "
						 "off.");
		else if (correlationStep && !energy && MoreElectronsThanFunctions(input, geometry))
			issues.Block("The molecule has more electrons than basis functions, and terco stops "
						 "with a memory error beyond an energy (its issue 376). Use a larger "
						 "basis or turn density fitting off.");
	}
	CheckPolarizability(input, geometry, issues);
	CheckExcitedStates(input, issues);
	CheckEcp(input, geometry, issues);
	if (!IsXtb(method)) CheckAngularMomentum(input, geometry, issues);

	CheckOptimizer(input, issues);
	if (RunsFrequencies(input.task) && input.hessianMethod == HessianMethod::Analytical) {
		const std::string without = WithoutAnalyticalHessian(input, geometry);
		if (!without.empty())
			issues.Remark("terco has no analytical Hessian for " + without +
						  ". The file asks for finite differences of the gradient instead, "
						  "which is slower.");
	}
	if (RunsFrequencies(input.task) && input.thermochemistry.symmetryNumber == 1)
		issues.Remark("The entropy uses rotational symmetry number 1. Set it for a symmetric "
					  "molecule.");
}

std::vector<InputFile> WriteTerco(const ProgramInput & input, const InputGeometry & geometry,
								  const std::string & stem) {
	const bool correlationStep = HasCorrelationStep(input);
	const std::string xyzName = stem + ".xyz";

	std::string toml;
	std::string section;
	const auto add = [&section](const char * key, const std::string & value) {
		section += std::string(key) + " = " + value + "\n";
	};
	const auto addFlag = [&add](const char * key, bool set) {
		if (set) add(key, "true");
	};
	const auto close = [&toml, &section](const char * name) {
		if (section.empty()) return;
		if (!toml.empty()) toml += "\n";
		toml += std::string("[") + name + "]\n" + section;
		section.clear();
	};

	add("geometry", Quoted(xyzName));
	add("charge", std::to_string(input.charge));
	add("unpaired", std::to_string(input.multiplicity - 1));
	close("molecule");

	add("main", Quoted(input.basis));
	if (correlationStep) add("auxiliary", Quoted(input.correlation.fittingBasis));
	if (input.scf.densityFitted) add("jk_auxiliary", Quoted(input.scf.fittingBasis));
	addFlag("cartesian", input.cartesianBasis);
	close("basis");

	if (input.method == InputMethod::Dft) add("functional", Quoted(input.functional));
	if (input.scf.maxIterations) add("max_iterations", std::to_string(*input.scf.maxIterations));
	if (input.scf.energyTolerance) add("energy_tol", FloatText(*input.scf.energyTolerance));
	addFlag("density_fitted", input.scf.densityFitted);
	close("scf");

	if (input.solvation.model != InputSolvation::None) {
		add("model", input.solvation.model == InputSolvation::Cpcm ? "\"cpcm\"" : "\"iefpcm\"");
		add("epsilon", FloatText(input.solvation.dielectric));
	}
	close("solvation");

	if (input.method == InputMethod::RiMp2) add("method", "\"rimp2\"");
	if (input.method == InputMethod::RiCcsd) add("method", "\"ri-ccsd\"");
	if (input.method == InputMethod::RiCcsdT) add("method", "\"ri-ccsd(t)\"");
	// A double hybrid takes frozen_core without a method.
	if (!input.correlation.frozenCore && correlationStep) add("frozen_core", "0");
	close("correlation");

	const bool follows = input.task == InputTask::Gradient || Optimizes(input.task);
	if (input.excitedStates.enabled) {
		add("enabled", "true");
		add("roots", std::to_string(input.excitedStates.count));
		if (follows) add("target_root", std::to_string(input.excitedStates.target));
		add("approximation",
			input.excitedStates.method == ExcitedStateMethod::Tda ? "\"tda\"" : "\"rpa\"");
	}
	close("tddft");

	addFlag("gradient", input.task == InputTask::Gradient);
	addFlag("polarizability", input.properties.polarizability);
	addFlag("hessian", RunsFrequencies(input.task));
	addFlag("optimize", Optimizes(input.task));
	close("driver");

	// terco's default is finite differences.
	if (RunsFrequencies(input.task) && input.hessianMethod == HessianMethod::Analytical &&
		WithoutAnalyticalHessian(input, geometry).empty())
		add("method", "\"analytic\"");
	close("hessian");

	if (RunsFrequencies(input.task)) {
		const ProgramInput::Thermochemistry defaults;
		const ProgramInput::Thermochemistry & thermo = input.thermochemistry;
		if (thermo.temperature != defaults.temperature)
			add("temperature", FloatText(thermo.temperature));
		if (thermo.pressure != defaults.pressure) add("pressure", FloatText(thermo.pressure));
		if (thermo.symmetryNumber != defaults.symmetryNumber)
			add("symmetry_number", std::to_string(thermo.symmetryNumber));
	}
	close("thermo");

	if (Optimizes(input.task)) {
		if (input.optimization.maxSteps)
			add("max_steps", std::to_string(*input.optimization.maxSteps));
		if (input.optimization.gradientTolerance)
			add("gradient_tol", FloatText(*input.optimization.gradientTolerance));
		for (const auto & [key, word] : OptimizerKeywords(input.program, input.optimization))
			add(key, Quoted(word));
	}
	close("opt");

	add("json", Quoted(stem + "_out.json"));
	close("output");

	const std::string title = OneLine(input.title);
	if (!input.title.empty()) toml = "# " + title + "\n" + toml;

	std::ostringstream xyz;
	xyz.imbue(std::locale::classic());
	xyz << geometry.Atoms() << "\n" << title << "\n" << std::fixed << std::setprecision(8);
	for (std::size_t i = 0; i < geometry.Atoms() && 3 * i + 2 < geometry.coordinates.size(); i++) {
		const char * symbol = ElementSymbol(geometry.elements[i]);
		xyz << (symbol ? symbol : "X");
		for (std::size_t j = 0; j < 3; j++) xyz << " " << geometry.coordinates[3 * i + j];
		xyz << "\n";
	}

	return {{stem + ".toml", toml}, {xyzName, xyz.str()}};
}

} // namespace mmp::input
