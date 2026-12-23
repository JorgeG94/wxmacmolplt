/*
 * metalquicha's input deck and what metalquicha refuses. metalquicha rejects
 * unknown keys, so only the keys of the chosen options are written.
 */

#include "ProgramInputDetail.h"

#include "nlohmann/json.hpp"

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
	if (input.properties.spinSpinCoupling) CheckProperty(input, "Spin-spin coupling", issues);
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

Json Keywords(const ProgramInput & input, bool ecp) {
	const bool xtb = IsXtb(input.method);
	const Functional functional = UsedFunctional(input);
	Json keywords = Json::object();

	Json scf = Json::object();
	if (input.scf.maxIterations) scf["maxiter"] = *input.scf.maxIterations;
	if (input.scf.energyTolerance) scf["tolerance"] = *input.scf.energyTolerance;
	if (input.scf.densityFitted && !xtb) scf["density_fitting"] = true;
	if (!scf.empty()) keywords["scf"] = scf;

	if (!input.correlation.frozenCore && (IsCorrelated(input.method) || functional.doubleHybrid)) {
		keywords["correlation"] = {{"freeze_core", false}};
		// With an ECP the count has to be given too.
		if (ecp) keywords["correlation"]["n_frozen_core"] = 0;
	}

	if (Optimizes(input.task)) {
		Json optimization = Json::object();
		if (input.optimization.maxSteps) optimization["max_steps"] = *input.optimization.maxSteps;
		if (input.optimization.gradientTolerance)
			optimization["gradient_tolerance"] = *input.optimization.gradientTolerance;
		if (!optimization.empty()) keywords["optimization"] = optimization;
	}

	if (RunsFrequencies(input.task)) {
		const ProgramInput::Thermochemistry defaults;
		Json hessian = Json::object();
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

	CheckSolvation(input, issues);
	CheckExcitedStates(input, issues);
	CheckProperties(input, issues);
	CheckEcp(input, geometry, issues);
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
	const Json keywords = Keywords(input, ecp);
	if (!keywords.empty()) root["keywords"] = keywords;

	Json properties = Json::object();
	if (input.properties.nmrShielding) properties["nmr"] = Json::object();
	if (input.properties.spinSpinCoupling) properties["spin_spin_coupling"] = Json::object();
	if (input.properties.polarizability) properties["polarizability"] = Json::object();
	if (input.properties.raman) properties["raman"] = Json::object();
	if (!properties.empty()) root["properties"] = properties;
	root["driver"] = DriverName(input.task);

	// replace: a name or title that is not UTF-8 must not throw.
	return {{stem + ".json", root.dump(2, ' ', false, Json::error_handler_t::replace) + "\n"}};
}

} // namespace mmp::input
