/*
 * metalquicha's input deck and what metalquicha refuses. metalquicha rejects
 * unknown keys, so only the keys of the chosen options are written.
 */

#include "MqcFragmentInput.h"
#include "ProgramInputDetail.h"

#include "nlohmann/json.hpp"

#include <algorithm>
#include <cctype>

namespace mmp::input {

namespace {

using Json = nlohmann::ordered_json;

const char * MethodName(InputMethod method) {
	switch (method) {
		case InputMethod::HartreeFock:
			return "hf";
		case InputMethod::Dft:
			return "dft";
		case InputMethod::Mp2:
			return "mp2";
		case InputMethod::RiMp2:
			return "ri-mp2";
		case InputMethod::Ccsd:
			return "ccsd";
		case InputMethod::RiCcsd:
			return "ri-ccsd";
		case InputMethod::CcsdT:
			return "ccsd(t)";
		case InputMethod::RiCcsdT:
			return "ri-ccsd(t)";
		case InputMethod::Gfn1Xtb:
			return "gfn1";
		case InputMethod::Gfn2Xtb:
			return "gfn2";
	}
	return "hf";
}

const char * DriverName(InputTask task) {
	switch (task) {
		case InputTask::Energy:
			return "Energy";
		case InputTask::Gradient:
			return "Gradient";
		case InputTask::Optimize:
		case InputTask::OptimizeAndFrequencies: // not offered
			return "Optimize";
		case InputTask::Frequencies:
			return "Hessian";
	}
	return "Energy";
}

const char * SpinName(ExcitedStateSpin spin) {
	switch (spin) {
		case ExcitedStateSpin::Singlet:
			return "singlet";
		case ExcitedStateSpin::Triplet:
			return "triplet";
		case ExcitedStateSpin::Both:
			return "both";
	}
	return "singlet";
}

const char * SchemeName(PopulationScheme scheme) {
	switch (scheme) {
		case PopulationScheme::Mulliken:
			return "mulliken";
		case PopulationScheme::Lowdin:
			return "lowdin";
		case PopulationScheme::Chelpg:
			return "chelpg";
		case PopulationScheme::Hirshfeld:
			return "hirshfeld";
		case PopulationScheme::Mbis:
			return "mbis";
	}
	return "mulliken";
}

/// Whether metalquicha has a short name for the functional (mqc_xc_spec.f90);
/// every other name goes to libxc, which knows only its own long ones.
bool OwnName(const std::string & functional) {
	static const char * const names[] = {
		"b2plyp",    "b2gp-plyp", "b2gpplyp", "mpw2plyp", "mpw2-plyp", "b3lyp",
		"wb97x",     "wb97x-v",   "wb97xv",   "wb97m-v",  "wb97mv",    "b97m-v",
		"b97mv",     "cam-b3lyp", "camb3lyp", "pbe0",     "pbeh",      "bhhlyp",
		"bhandhlyp", "bh&hlyp",   "tpss",     "m06-l",    "m06l",      "r2scan",
		"r2scan01",  "scan",      "scan0",    "r2scan0",  "r2scanh",   "r2scan50",
		"blyp",      "pbe",       "svwn",     "svwn5",    "lda",       "lsda"};
	std::string lower;
	for (char c : functional)
		lower += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
	for (const char * name : names)
		if (lower == name) return true;
	return false;
}

void CheckSolvation(const ProgramInput & input, Issues & issues) {
	if (input.solvation.model == InputSolvation::None) return;
	if (IsXtb(input.method)) {
		if (input.solvation.model == InputSolvation::Iefpcm)
			issues.Block("metalquicha has no IEF-PCM for GFN methods. Use C-PCM.");
		return;
	}
	if (IsCoupledCluster(input.method))
		issues.Block("metalquicha cannot solvate coupled cluster. Turn solvation off or use "
					 "another method.");
	else if (UsedFunctional(input).doubleHybrid)
		issues.Block("metalquicha cannot solvate a double hybrid. Turn solvation off or use "
					 "another functional.");
	else if (input.task != InputTask::Energy)
		issues.Block("metalquicha computes only energies in solvent with this method. Choose "
					 "Energy or turn solvation off.");
}

void CheckExcitedStates(const ProgramInput & input, Issues & issues) {
	if (!input.excitedStates.enabled) return;
	const Functional functional = UsedFunctional(input);
	if (input.task != InputTask::Energy)
		issues.Block("metalquicha computes excited states only with an Energy run.");
	if (!IsScfMethod(input.method))
		issues.Block("metalquicha computes excited states only with Hartree-Fock or DFT.");
	if (input.scf.densityFitted && !IsXtb(input.method))
		issues.Block("Excited states do not work with density fitting. Turn it off.");
	if (input.solvation.model != InputSolvation::None)
		issues.Block("Excited states do not work with solvation. Turn it off.");
	if (functional.doubleHybrid || functional.metaGga || functional.vv10)
		issues.Block("Excited states do not work with double hybrid, meta-GGA or VV10 "
					 "functionals. Use an LDA, GGA or hybrid GGA.");
	if (input.multiplicity != 1)
		issues.Remark("An open shell has no spin label for its excited states; the choice of "
					  "singlet or triplet is ignored.");
}

void CheckProperty(const ProgramInput & input, const std::string & name, Issues & issues) {
	if (!IsScfMethod(input.method))
		issues.Block(name + " needs Hartree-Fock or DFT. Change the method or turn it off.");
	if (input.multiplicity != 1)
		issues.Block(name + " needs a closed shell (multiplicity 1). Turn it off.");
	if (input.scf.densityFitted && !IsXtb(input.method))
		issues.Block(name + " does not work with density fitting. Turn one of them off.");
}

void CheckProperties(const ProgramInput & input, Issues & issues) {
	const bool solvated = input.solvation.model != InputSolvation::None;
	if (input.properties.nmrShielding) CheckProperty(input, "NMR shielding", issues);
	if (input.properties.spinSpinCoupling) {
		CheckProperty(input, "Spin-spin coupling", issues);
		// It computes the couplings and leaves them out of the result.
		if (RunsFrequencies(input.task))
			issues.Block("Spin-spin coupling: metalquicha reports none from a frequency "
						 "calculation. Turn it off or choose Energy.");
	}
	if (input.properties.polarizability) {
		CheckProperty(input, "Polarizability", issues);
		if (solvated) issues.Block("Polarizability does not work with solvation. Turn one off.");
	}
	if (input.properties.raman) {
		CheckProperty(input, "Raman", issues);
		if (input.task != InputTask::Frequencies)
			issues.Block("Raman intensities need a frequency calculation.");
		if (UsedFunctional(input).doubleHybrid)
			issues.Block("Raman intensities do not work with a double hybrid functional.");
		if (solvated) issues.Block("Raman intensities do not work with solvation. Turn one off.");
	}
}

/// The analyses of the density: fukui, charges, bond orders, the orbital
/// analyses and the bonding analysis. Whether metalquicha runs one at all.
void CheckAnalysis(const ProgramInput & input, const std::string & name, Issues & issues) {
	if (IsXtb(input.method))
		issues.Block(name + ": not computed with GFN methods. Turn it off or use Hartree-Fock "
							"or DFT.");
	// It runs them and leaves them out of the result without a word.
	if (RunsFrequencies(input.task))
		issues.Block(name + ": metalquicha reports none from a frequency calculation. Turn it "
							"off or choose Energy.");
}

/// Elements and potentials a population scheme cannot take.
void CheckScheme(PopulationScheme scheme, const std::string & name, const ProgramInput & input,
				 const InputGeometry & geometry, Issues & issues) {
	if (IsXtb(input.method)) return;
	const std::vector<int> & elements = geometry.elements;
	if (scheme == PopulationScheme::Hirshfeld && HeaviestElement(geometry) > 36)
		issues.Block(name + ": Hirshfeld populations cover H to Kr only. Choose another "
							"population.");
	if (scheme == PopulationScheme::Mbis && UsesEcp(input, geometry))
		issues.Block(name + ": MBIS does not work with an effective core potential. Choose "
							"another scheme or a basis without one.");
	// CHELPG needs a van der Waals radius (mqc_elements.f90).
	const auto noRadius = [](int z) {
		return (z >= 21 && z <= 27) || (z >= 39 && z <= 45) || (z >= 57 && z <= 77) ||
			   (z >= 89 && z <= 91) || z >= 93;
	};
	if (scheme == PopulationScheme::Chelpg &&
		std::any_of(elements.begin(), elements.end(), noRadius))
		issues.Block(name + ": CHELPG has no van der Waals radius for one of the elements. "
							"Choose another scheme.");
}

void CheckFukui(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	const std::string name = "Fukui indices";
	CheckAnalysis(input, name, issues);
	if (input.multiplicity != 1)
		issues.Block(name + " need a closed shell (multiplicity 1). Turn them off.");
	const PopulationScheme scheme = input.properties.fukuiPopulation;
	if (scheme == PopulationScheme::Lowdin || scheme == PopulationScheme::Mbis)
		issues.Block(name + ": use Hirshfeld, CHELPG or Mulliken populations.");
	else
		CheckScheme(scheme, name, input, geometry, issues);
}

void CheckNaturalOrbitals(const ProgramInput & input, Issues & issues) {
	const std::string name = "Natural orbitals";
	CheckAnalysis(input, name, issues);
	if (input.method == InputMethod::Mp2 || IsCoupledCluster(input.method))
		issues.Block(name + " need Hartree-Fock, DFT or RI-MP2. Change the method or turn them "
							"off.");
	// RI-MP2 takes them from its relaxed density.
	if (input.method != InputMethod::RiMp2) return;
	if (input.multiplicity != 1)
		issues.Block(name + " of RI-MP2 need a closed shell (multiplicity 1). Turn them off.");
	if (input.solvation.model != InputSolvation::None)
		issues.Block(name + " of RI-MP2 do not work with solvation. Turn one of them off.");
}

void CheckIntrinsicOrbitals(const ProgramInput & input, const InputGeometry & geometry,
							Issues & issues) {
	const std::string name = "Intrinsic orbitals";
	CheckAnalysis(input, name, issues);
	if (IsCorrelated(input.method))
		issues.Block(name + " need Hartree-Fock or DFT. Change the method or turn them off.");
	const bool outside = std::any_of(geometry.elements.begin(), geometry.elements.end(),
									 [](int z) { return z == 19 || z > 36; });
	if (outside && !IsXtb(input.method))
		issues.Block(name + " cover H to Kr without potassium. Turn them off.");
}

/// Whether the shipped basis gives the molecule Cartesian d functions (the
/// function_type of its files; the whole molecule then is Cartesian).
bool CartesianByItself(const std::string & basis, const InputGeometry & geometry) {
	struct Cartesian {
		const char * basis;
		int first;
		int last;
	};
	static const Cartesian sets[] = {
		{"6-31g*", 3, 36},   {"6-31g**", 3, 36},   {"6-31g", 19, 36},     {"3-21g", 21, 55},
		{"6-311g*", 11, 18}, {"6-311g**", 11, 18}, {"6-311++g**", 11, 18}};
	const std::string name = Lowercase(basis);
	for (const Cartesian & set : sets)
		if (name == set.basis)
			return std::any_of(geometry.elements.begin(), geometry.elements.end(),
							   [&set](int z) { return z >= set.first && z <= set.last; });
	return false;
}

void CheckBondingAnalysis(const ProgramInput & input, const InputGeometry & geometry,
						  Issues & issues) {
	const std::string name = "Bonding analysis";
	const ProgramInput::Properties & asked = input.properties;
	CheckAnalysis(input, name, issues);
	if (input.method == InputMethod::Dft)
		issues.Block(name + " is not defined for DFT. Choose Hartree-Fock or turn it off.");
	// Its minimal basis is spherical, and the two must be of one kind. It runs
	// and leaves the analysis out of the result.
	if (!IsXtb(input.method) && (input.cartesianBasis || CartesianByItself(input.basis, geometry)))
		issues.Block(name + " does not work with Cartesian basis functions, which this basis "
							"set or the Cartesian option gives. Choose a spherical basis such "
							"as def2-svp or cc-pvdz.");
	if (input.multiplicity != 1)
		issues.Block(name + " needs a closed shell (multiplicity 1). Turn it off.");
	if (UsesEcp(input, geometry))
		issues.Block(name + " does not work with an effective core potential. Turn it off or "
							"use a basis without one.");
	// The elements of metalquicha's minimal basis (basis_sets/aambs).
	if (HeaviestElement(geometry) > 54 && !IsXtb(input.method))
		issues.Block(name + " covers H to Xe only. Turn it off.");
	if (asked.bondingEnergy && input.solvation.model != InputSolvation::None)
		issues.Block("The energy decomposition does not work with solvation. Turn one of them "
					 "off.");
	if ((asked.bondingCube || asked.bondingMolden) && Optimizes(input.task))
		issues.Block("Orbital files (cube, Molden) are written for one geometry. Turn them off "
					 "or choose Energy or Gradient.");
	// Molden defines no functions above g, and cc-pVQZ has h on Sc to Zn.
	const bool transitionMetal = std::any_of(geometry.elements.begin(), geometry.elements.end(),
											 [](int z) { return z >= 21 && z <= 30; });
	if (asked.bondingMolden && !IsXtb(input.method) && Lowercase(input.basis) == "cc-pvqz" &&
		transitionMetal)
		issues.Block("A Molden file cannot hold this basis set (h functions or higher). Turn "
					 "the file off or use a smaller basis.");
}

void CheckAnalyses(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	const ProgramInput::Properties & asked = input.properties;
	if (asked.fukui) CheckFukui(input, geometry, issues);
	if (asked.charges) {
		CheckAnalysis(input, "Atomic charges", issues);
		CheckScheme(asked.chargeScheme, "Atomic charges", input, geometry, issues);
	}
	if (asked.bondOrders) CheckAnalysis(input, "Bond orders", issues);
	if (asked.naturalOrbitals) CheckNaturalOrbitals(input, issues);
	if (asked.intrinsicOrbitals) CheckIntrinsicOrbitals(input, geometry, issues);
	if (asked.bondingAnalysis) CheckBondingAnalysis(input, geometry, issues);

	if (asked.relaxedDensity && RelaxedDensityApplies(input)) {
		if (input.multiplicity != 1)
			issues.Block("The relaxed MP2 density needs a closed shell (multiplicity 1). Turn "
						 "it off.");
		if (input.solvation.model != InputSolvation::None)
			issues.Block("The relaxed MP2 density does not work with solvation. Turn one of "
						 "them off.");
		if (asked.bondingAnalysis && asked.bondingEnergy)
			issues.Block("The energy decomposition does not work with the relaxed MP2 density. "
						 "Turn one of them off.");
	} else if (IsCorrelated(input.method) &&
			   (asked.fukui || asked.charges || asked.bondOrders || asked.bondingAnalysis)) {
		issues.Remark("Fukui indices, charges, bond orders and the bonding analysis describe "
					  "the Hartree-Fock reference, not the correlated wave function.");
	}
}

/// What metalquicha cannot do with an effective core potential.
void CheckEcp(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	if (!UsesEcp(input, geometry)) return;
	if (input.correlation.frozenCore &&
		(IsCorrelated(input.method) || UsedFunctional(input).doubleHybrid))
		issues.Block("With an effective core potential metalquicha cannot choose the frozen "
					 "core. Turn frozen core off.");
	if (input.properties.nmrShielding || input.properties.spinSpinCoupling ||
		input.properties.polarizability || input.properties.raman)
		issues.Block("metalquicha computes no NMR, spin-spin coupling, polarizability or Raman "
					 "data with an effective core potential. Turn them off or use a basis "
					 "without one.");
}

/// What metalquicha has no analytical Hessian for in a calculation that can
/// have a Hessian; "" when it has one. It then differences gradients by itself.
std::string WithoutAnalyticalHessian(const ProgramInput & input, const InputGeometry & geometry) {
	if (IsXtb(input.method)) return "GFN methods";
	if (input.method == InputMethod::RiCcsd || input.method == InputMethod::RiCcsdT)
		return "RI coupled cluster";
	if (input.multiplicity != 1) return "open shells";
	if (UsesEcp(input, geometry)) return "effective core potentials";
	if (input.scf.densityFitted) {
		if (input.method == InputMethod::Mp2) return "conventional MP2 with density fitting";
		if (UsedFunctional(input).rangeSeparated)
			return "range-separated functionals with density fitting";
	}
	return "";
}

void CheckHessian(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	if (!RunsFrequencies(input.task)) return;
	if (input.hessianMethod == HessianMethod::Numerical) {
		if (input.properties.raman)
			issues.Block("Raman intensities need the analytical Hessian. Choose it or turn them "
						 "off.");
		return;
	}
	const std::string without = WithoutAnalyticalHessian(input, geometry);
	if (!without.empty())
		issues.Remark("metalquicha has no analytical Hessian for " + without +
					  ". It takes finite differences of the gradient instead, which is slower.");
}

Json Keywords(const ProgramInput & input, bool ecp) {
	const bool xtb = IsXtb(input.method);
	const Functional functional = UsedFunctional(input);
	Json keywords = Json::object();

	Json scf = Json::object();
	if (input.scf.maxIterations) scf["maxiter"] = *input.scf.maxIterations;
	if (input.scf.energyTolerance) scf["tolerance"] = *input.scf.energyTolerance;
	if (input.scf.densityFitted && !xtb) scf["density_fitting"] = true;
	if (!scf.empty()) keywords["scf"] = scf;

	const bool correlates = IsCorrelated(input.method) || functional.doubleHybrid;
	// The Fukui analysis counts a frozen core even without correlation, and
	// cannot with an ECP.
	if ((!input.correlation.frozenCore && correlates) ||
		(ecp && input.properties.fukui && !correlates)) {
		keywords["correlation"] = {{"freeze_core", false}};
		// With an ECP the count has to be given too.
		if (ecp) keywords["correlation"]["n_frozen_core"] = 0;
	}

	if (Optimizes(input.task)) {
		Json optimization = Json::object();
		if (input.optimization.maxSteps) optimization["max_steps"] = *input.optimization.maxSteps;
		if (input.optimization.gradientTolerance)
			optimization["gradient_tolerance"] = *input.optimization.gradientTolerance;
		for (const auto & [key, word] : OptimizerKeywords(input.program, input.optimization))
			optimization[key] = word;
		if (!optimization.empty()) keywords["optimization"] = optimization;
	}

	if (RunsFrequencies(input.task)) {
		const ProgramInput::Thermochemistry defaults;
		Json hessian = Json::object();
		if (input.hessianMethod == HessianMethod::Numerical) hessian["method"] = "semi-numerical";
		if (input.thermochemistry.temperature != defaults.temperature)
			hessian["temperature"] = input.thermochemistry.temperature;
		if (input.thermochemistry.pressure != defaults.pressure)
			hessian["pressure"] = input.thermochemistry.pressure;
		if (!hessian.empty()) keywords["hessian"] = hessian;
	}

	if (input.solvation.model != InputSolvation::None) {
		const char * model = input.solvation.model == InputSolvation::Cpcm ? "cpcm" : "iefpcm";
		if (xtb) {
			keywords["xtb"] = {{"solvation_model", "cpcm"},
							   {"dielectric", input.solvation.dielectric}};
		} else {
			keywords["pcm"] = {{"method", model}, {"dielectric", input.solvation.dielectric}};
			if (input.method == InputMethod::Mp2 || input.method == InputMethod::RiMp2)
				keywords["pcm"]["correlation"] = "pte";
		}
	}

	if (input.excitedStates.enabled) {
		Json excited = Json::object();
		excited["n_states"] = input.excitedStates.count;
		excited["method"] = input.excitedStates.method == ExcitedStateMethod::Tda ? "tda" : "rpa";
		if (input.multiplicity == 1) excited["spin"] = SpinName(input.excitedStates.spin);
		keywords["excited_states"] = excited;
	}
	return keywords;
}

/// The requests for analyses of the density; a setting that is the program's
/// default is not written.
void AddAnalyses(const ProgramInput & input, Json & properties) {
	const ProgramInput::Properties defaults;
	const ProgramInput::Properties & asked = input.properties;
	if (asked.fukui) {
		properties["fukui"] = Json::object();
		if (asked.fukuiPopulation != defaults.fukuiPopulation)
			properties["fukui"]["population"] = SchemeName(asked.fukuiPopulation);
	}
	if (asked.charges) {
		properties["charges"] = Json::object();
		if (asked.chargeScheme != defaults.chargeScheme)
			properties["charges"]["scheme"] = SchemeName(asked.chargeScheme);
	}
	if (asked.bondOrders) {
		properties["bond_orders"] = Json::object();
		if (asked.bondOrderScheme != defaults.bondOrderScheme)
			properties["bond_orders"]["scheme"] = "wiberg_lowdin";
	}
	if (asked.naturalOrbitals) properties["natural_orbitals"] = Json::object();
	if (asked.intrinsicOrbitals) {
		properties["intrinsic_orbitals"] = Json::object();
		if (asked.intrinsicLocalization != defaults.intrinsicLocalization)
			properties["intrinsic_orbitals"]["exponent"] = 2;
	}
	if (asked.relaxedDensity && RelaxedDensityApplies(input)) properties["density"] = "relaxed";
	if (asked.bondingAnalysis) {
		Json & analysis = properties["bonding_analysis"];
		analysis["type"] = "gms_quao";
		if (asked.bondingEnergy) analysis["energy_decomposition"] = true;
		if (asked.bondingMolden) analysis["molden"] = true;
		// One file for all orbitals: its name is known before the run.
		if (asked.bondingCube) analysis["cube"] = {{"single_file", true}};
	}
}

} // namespace

void CheckMqc(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	const InputMethod method = input.method;
	const bool energy = input.task == InputTask::Energy;
	const bool open = input.multiplicity != 1;
	const Functional functional = UsedFunctional(input);

	if (method == InputMethod::Dft && functional.known && !OwnName(input.functional))
		issues.Block("metalquicha does not know \"" + OneLine(input.functional) +
					 "\" by that name. Choose a listed functional or give libxc's name for it.");
	if (!Offers(InputProgram::Metalquicha, input.task))
		issues.Block("metalquicha cannot optimize and compute frequencies in one run. Run the "
					 "optimization first, then the frequencies.");
	if ((method == InputMethod::Ccsd || method == InputMethod::CcsdT) && !energy)
		issues.Block("metalquicha computes only energies with conventional coupled cluster. "
					 "Choose Energy or an RI coupled cluster method.");
	if (method == InputMethod::RiCcsd || method == InputMethod::RiCcsdT) {
		if (open)
			issues.Block("metalquicha's RI coupled cluster needs a closed shell "
						 "(multiplicity 1).");
		if (!energy && input.scf.densityFitted)
			issues.Block("RI coupled cluster beyond an energy does not work with a density-fitted "
						 "SCF. Turn density fitting off.");
	}
	if (method == InputMethod::Mp2 && open && !energy)
		issues.Block("metalquicha computes only the energy of open-shell MP2. RI-MP2 can do "
					 "more.");
	if (functional.doubleHybrid && !energy) {
		if (open) issues.Block("An open-shell double hybrid can only compute an energy.");
		if (input.correlation.frozenCore)
			issues.Block("A double hybrid beyond an energy needs all electrons correlated. Turn "
						 "frozen core off.");
	}
	if ((functional.metaGga || functional.rangeSeparated) && open && !energy)
		issues.Block("metalquicha computes only energies for open shells with meta-GGA or "
					 "range-separated functionals.");

	if (open && input.scf.densityFitted && !IsXtb(method)) {
		if (method == InputMethod::Ccsd || method == InputMethod::CcsdT)
			issues.Block("metalquicha has no open-shell coupled cluster with a density-fitted "
						 "SCF. Turn density fitting off.");
		if (functional.doubleHybrid)
			issues.Block("metalquicha refuses an open-shell double hybrid with a density-fitted "
						 "SCF. Turn density fitting off.");
		if (method == InputMethod::RiMp2 && !energy)
			issues.Block("Open-shell RI-MP2 with a density-fitted SCF gives energies only. Turn "
						 "density fitting off or choose Energy.");
	}

	const ProgramInput::Optimization & optimization = input.optimization;
	if (Optimizes(input.task) && optimization.target == OptimizationTarget::TransitionState &&
		optimization.saddleMethod == SaddleMethod::Prfo &&
		optimization.coordinates == OptimizationCoordinates::Cartesian)
		issues.Remark("In Cartesian coordinates metalquicha's P-RFO tends to follow a rotation of "
					  "the molecule and not converge. Use DLC, or HDLC for several molecules.");

	CheckHessian(input, geometry, issues);
	CheckSolvation(input, issues);
	CheckExcitedStates(input, issues);
	CheckProperties(input, issues);
	CheckAnalyses(input, geometry, issues);
	CheckEcp(input, geometry, issues);
	CheckFragments(input, geometry, issues);
}

std::vector<InputFile> WriteMqc(const ProgramInput & input, const InputGeometry & geometry,
								const std::string & stem) {
	const bool xtb = IsXtb(input.method);
	const bool ecp = UsesEcp(input, geometry);

	Json symbols = Json::array();
	for (int element : geometry.elements) {
		const char * symbol = ElementSymbol(element);
		symbols.push_back(symbol ? symbol : "X");
	}
	Json molecule = Json::object();
	molecule["symbols"] = symbols;
	molecule["geometry"] = geometry.coordinates;
	molecule["molecular_charge"] = input.charge;
	molecule["molecular_multiplicity"] = input.multiplicity;
	if (IsFragmented(input, geometry)) AddFragments(geometry.fragments, molecule);

	Json model = Json::object();
	model["method"] = MethodName(input.method);
	if (!xtb) {
		model["basis"] = input.basis;
		if (ecp) model["ecp"] = "def2-ecp";
		if (input.method == InputMethod::Dft) model["functional"] = input.functional;
		if (IsRi(input.method))
			model["aux_basis"] = input.correlation.fittingBasis;
		else if (input.scf.densityFitted)
			model["aux_basis"] = input.scf.fittingBasis;
		if (input.cartesianBasis) model["cartesian"] = true;
	}

	Json root = Json::object();
	root["schema"] = {{"name", "mqc-frag"}, {"version", "1.0"}};
	if (!input.title.empty()) root["title"] = input.title;
	root["molecules"] = Json::array({molecule});
	root["model"] = model;
	Json keywords = Keywords(input, ecp);
	if (IsFragmented(input, geometry))
		keywords["fragmentation"] = FragmentationKeywords(input, geometry.fragments);
	if (!keywords.empty()) root["keywords"] = keywords;

	Json properties = Json::object();
	if (input.properties.nmrShielding) properties["nmr"] = Json::object();
	if (input.properties.spinSpinCoupling) properties["spin_spin_coupling"] = Json::object();
	if (input.properties.polarizability) properties["polarizability"] = Json::object();
	if (input.properties.raman) properties["raman"] = Json::object();
	AddAnalyses(input, properties);
	if (!properties.empty()) root["properties"] = properties;
	root["driver"] = DriverName(input.task);

	// replace: a name or title that is not UTF-8 must not throw.
	return {{stem + ".json", root.dump(2, ' ', false, Json::error_handler_t::replace) + "\n"}};
}

} // namespace mmp::input
