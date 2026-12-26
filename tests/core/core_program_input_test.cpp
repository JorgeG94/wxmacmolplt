/*
 * The metalquicha and terco input writers (ProgramInput.h): the exact text of
 * a few files, what is left out, what the programs refuse next to what they
 * accept, escaping, numbers under a comma locale, and reading the files back.
 *
 * Usage: core_program_input_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "InputData.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "ProgramInput.h"
#include "Progress.h"
#include "TestPrefs.h"

#include <clocale>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <locale>
#include <string>
#include <utility>
#include <vector>

#ifdef _WIN32
#include <process.h>
#define MMP_GETPID _getpid
#else
#include <unistd.h>
#define MMP_GETPID getpid
#endif

namespace fs = std::filesystem;
using namespace mmp;

namespace {

int failures = 0;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

struct Job {
	ProgramInput input;
	InputGeometry geometry;
};
using Change = std::function<void(Job &)>;

InputGeometry Water() {
	return {{8, 1, 1}, {0.0, 0.0, 0.1173, 0.0, 0.757, -0.4692, 0.0, -0.757, -0.4692}};
}

Job Make(InputProgram program) {
	Job job;
	job.input.program = program;
	job.geometry = Water();
	return job;
}

std::string Text(const Job & job, std::size_t file = 0) {
	const std::vector<InputFile> files = WriteProgramInput(job.input, job.geometry, "water");
	return file < files.size() ? files[file].text : std::string();
}

bool Has(const std::string & text, const std::string & what) {
	return text.find(what) != std::string::npos;
}

void Same(const std::string & got, const std::string & expected, int line) {
	if (got == expected) return;
	std::printf("FAIL  line %d: text differs; got:\n%s---- expected:\n%s----\n", line, got.c_str(),
				expected.c_str());
	failures++;
}

/// The blocking (or remark) sentences of a job, one per line.
std::string Sentences(const Job & job, bool blocking) {
	std::string all;
	for (const InputIssue & issue : CheckProgramInput(job.input, job.geometry))
		if (issue.blocks == blocking) all += issue.text + "\n";
	return all;
}

// --- Exact text ----------------------------------------------------------------

const char * const kMqcPlain = R"({
  "schema": {
    "name": "mqc-frag",
    "version": "1.0"
  },
  "molecules": [
    {
      "symbols": [
        "O",
        "H",
        "H"
      ],
      "geometry": [
        0.0,
        0.0,
        0.1173,
        0.0,
        0.757,
        -0.4692,
        0.0,
        -0.757,
        -0.4692
      ],
      "molecular_charge": 0,
      "molecular_multiplicity": 1
    }
  ],
  "model": {
    "method": "hf",
    "basis": "def2-svp"
  },
  "driver": "Energy"
}
)";

const char * const kTercoPlain = R"([molecule]
geometry = "water.xyz"
charge = 0
unpaired = 0

[basis]
main = "def2-svp"

[output]
json = "water_out.json"
)";

const char * const kXyz = "3\n\n"
						  "O 0.00000000 0.00000000 0.11730000\n"
						  "H 0.00000000 0.75700000 -0.46920000\n"
						  "H 0.00000000 -0.75700000 -0.46920000\n";

Job FullMqc() {
	Job job = Make(InputProgram::Metalquicha);
	ProgramInput & in = job.input;
	in.task = InputTask::Frequencies;
	in.method = InputMethod::Dft;
	in.functional = "pbe0";
	in.title = "water \"test\"";
	in.cartesianBasis = true;
	in.scf.densityFitted = true;
	in.scf.maxIterations = 50;
	in.scf.energyTolerance = 1e-8;
	in.thermochemistry.temperature = 310.0;
	return job;
}

Job FullTerco() {
	Job job = Make(InputProgram::Terco);
	ProgramInput & in = job.input;
	in.task = InputTask::Optimize;
	in.method = InputMethod::Dft;
	in.functional = "b2plyp";
	in.title = "water dimer\nsecond line";
	in.correlation.frozenCore = false;
	in.scf.maxIterations = 50;
	in.scf.energyTolerance = 1e-8;
	in.optimization.maxSteps = 20;
	in.optimization.gradientTolerance = 1e-4;
	return job;
}

void TestExactText() {
	Same(Text(Make(InputProgram::Metalquicha)), kMqcPlain, __LINE__);
	Same(Text(Make(InputProgram::Terco)), kTercoPlain, __LINE__);
	Same(Text(Make(InputProgram::Terco), 1), kXyz, __LINE__);

	std::string full = Text(FullMqc());
	const std::size_t at = full.find("  \"model\"");
	CHECK(at != std::string::npos);
	Same(full.substr(at == std::string::npos ? 0 : at), R"(  "model": {
    "method": "dft",
    "basis": "def2-svp",
    "functional": "pbe0",
    "aux_basis": "def2-universal-jkfit",
    "cartesian": true
  },
  "keywords": {
    "scf": {
      "maxiter": 50,
      "tolerance": 1e-08,
      "density_fitting": true
    },
    "hessian": {
      "temperature": 310.0
    }
  },
  "driver": "Hessian"
}
)",
		 __LINE__);
	CHECK(Has(full, "  \"title\": \"water \\\"test\\\"\",\n  \"molecules\""));

	Same(Text(FullTerco()), R"(# water dimer second line
[molecule]
geometry = "water.xyz"
charge = 0
unpaired = 0

[basis]
main = "def2-svp"
auxiliary = "cc-pvdz-rifit"

[scf]
functional = "b2plyp"
max_iterations = 50
energy_tol = 1e-08

[correlation]
frozen_core = 0

[driver]
optimize = true

[opt]
max_steps = 20
gradient_tol = 0.0001

[output]
json = "water_out.json"
)",
		 __LINE__);

	// The rest of the sections.
	Job job = Make(InputProgram::Terco);
	job.input.method = InputMethod::RiCcsdT;
	job.input.scf.densityFitted = true;
	job.input.solvation.model = InputSolvation::Iefpcm;
	job.input.solvation.dielectric = 78.0;
	std::string toml = Text(job);
	CHECK(Has(toml, "jk_auxiliary = \"def2-universal-jkfit\"\n"));
	CHECK(Has(toml, "[scf]\ndensity_fitted = true\n"));
	CHECK(Has(toml, "[solvation]\nmodel = \"iefpcm\"\nepsilon = 78.0\n"));
	CHECK(Has(toml, "[correlation]\nmethod = \"ri-ccsd(t)\"\n"));

	job = Make(InputProgram::Terco);
	job.input.task = InputTask::Gradient;
	job.input.excitedStates.enabled = true;
	job.input.excitedStates.count = 4;
	job.input.excitedStates.target = 2;
	job.input.excitedStates.method = ExcitedStateMethod::Rpa;
	CHECK(Has(Text(job), "[tddft]\nenabled = true\nroots = 4\ntarget_root = 2\n"
						 "approximation = \"rpa\"\n\n[driver]\ngradient = true\n"));
	job.input.task = InputTask::Energy;
	CHECK(!Has(Text(job), "target_root"));

	job = Make(InputProgram::Terco);
	job.input.task = InputTask::OptimizeAndFrequencies;
	job.input.thermochemistry.pressure = 2.0;
	job.input.thermochemistry.symmetryNumber = 2;
	CHECK(Has(Text(job), "[driver]\nhessian = true\noptimize = true\n\n"
						 "[hessian]\nmethod = \"analytic\"\n\n[thermo]\n"
						 "pressure = 2.0\nsymmetry_number = 2\n"));

	// metalquicha's solvation and excited states.
	job = Make(InputProgram::Metalquicha);
	job.input.method = InputMethod::RiMp2;
	job.input.solvation.model = InputSolvation::Iefpcm;
	job.input.correlation.frozenCore = false;
	std::string json = Text(job);
	CHECK(Has(json, "\"aux_basis\": \"cc-pvdz-rifit\""));
	CHECK(Has(json, "\"correlation\": {\n      \"freeze_core\": false"));
	CHECK(Has(json, "\"pcm\": {\n      \"method\": \"iefpcm\",\n      \"dielectric\": 78.3553,\n"
					"      \"correlation\": \"pte\""));
	job.input.method = InputMethod::HartreeFock;
	CHECK(!Has(Text(job), "pte"));

	job = Make(InputProgram::Metalquicha);
	job.input.method = InputMethod::Gfn2Xtb;
	job.input.solvation.model = InputSolvation::Cpcm;
	job.input.scf.densityFitted = true;
	job.input.cartesianBasis = true;
	job.input.correlation.frozenCore = false;
	json = Text(job);
	CHECK(Has(json, "\"model\": {\n    \"method\": \"gfn2\"\n  }"));
	CHECK(Has(json, "\"xtb\": {\n      \"solvation_model\": \"cpcm\",\n      \"dielectric\""));
	for (const char * absent : {"basis", "functional", "density_fitting", "cartesian", "\"pcm\"",
								"freeze_core", "\"scf\""})
		CHECK(!Has(json, absent));

	job = Make(InputProgram::Metalquicha);
	job.input.excitedStates.enabled = true;
	job.input.excitedStates.spin = ExcitedStateSpin::Both;
	CHECK(Has(Text(job), "\"excited_states\": {\n      \"n_states\": 3,\n      \"method\": "
						 "\"tda\",\n      \"spin\": \"both\""));
	job.input.multiplicity = 3;
	CHECK(!Has(Text(job), "\"spin\""));

	job = Make(InputProgram::Metalquicha);
	job.input.task = InputTask::Frequencies;
	job.input.properties = {true, true, true, true};
	CHECK(Has(Text(job), "\"properties\": {\n    \"nmr\": {},\n    \"spin_spin_coupling\": {},\n"
						 "    \"polarizability\": {},\n    \"raman\": {}\n  },\n"
						 "  \"driver\": \"Hessian\""));
}

InputGeometry HydrogenIodide() { return {{53, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.609}}; }

/// XH, or XH2 when the element has an even number of electrons.
InputGeometry Hydride(int element) {
	if (element % 2 != 0) return {{element, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.6}};
	return {{element, 1, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.6, 0.0, 0.0, -1.6}};
}

void TestEcpText() {
	Job job = Make(InputProgram::Metalquicha);
	job.geometry = HydrogenIodide();
	const auto block = [](const Job & of) {
		const std::string json = Text(of);
		const std::size_t from = json.find("  \"model\""), to = json.find("  \"driver\"");
		return from < to && to != std::string::npos ? json.substr(from, to - from) : json;
	};
	Same(block(job), R"(  "model": {
    "method": "hf",
    "basis": "def2-svp",
    "ecp": "def2-ecp"
  },
)",
		 __LINE__);
	job.input.method = InputMethod::RiMp2;
	job.input.correlation.frozenCore = false;
	Same(block(job), R"(  "model": {
    "method": "ri-mp2",
    "basis": "def2-svp",
    "ecp": "def2-ecp",
    "aux_basis": "cc-pvdz-rifit"
  },
  "keywords": {
    "correlation": {
      "freeze_core": false,
      "n_frozen_core": 0
    }
  },
)",
		 __LINE__);
	job.input.basis = "DEF2-TZVP";
	CHECK(Has(Text(job), "\"ecp\": \"def2-ecp\""));

	// No potential: another basis, nothing beyond Kr, or xTB.
	job.input.basis = "3-21g";
	CHECK(!Has(Text(job), "ecp"));
	CHECK(Has(Text(job), "\"freeze_core\": false\n    }"));
	job.input.basis = "def2-svp";
	job.geometry = Hydride(36);
	CHECK(!Has(Text(job), "ecp") && !Has(Text(job), "n_frozen_core"));
	job.geometry = Hydride(37);
	CHECK(Has(Text(job), "def2-ecp"));
	job.input.method = InputMethod::Gfn2Xtb;
	CHECK(!Has(Text(job), "ecp"));

	// terco attaches the potential itself.
	job = Make(InputProgram::Terco);
	job.geometry = HydrogenIodide();
	CHECK(!Has(Text(job), "ecp"));
}

void TestElementRemarks() {
	const auto remarks = [](InputProgram program, const char * basis, int element) {
		Job job = Make(program);
		job.input.basis = basis;
		job.geometry = Hydride(element);
		return Sentences(job, false);
	};
	const std::vector<std::pair<const char *, int>> highest = {{"6-31G", 36},
															   {"6-31g*", 36},
															   {"6-31g**", 36},
															   {"6-31+g*", 18},
															   {"6-31++g**", 18},
															   {"6-31g(2df,p)", 18},
															   {"6-311++g(3df,3pd)", 18},
															   {"6-311+g*", 20},
															   {"6-311++g(2d,2p)", 20},
															   {"6-311g**", 53},
															   {"cc-pvdz", 36},
															   {"aug-cc-pvtz", 36},
															   {"sto-3g", 54},
															   {"3-21g", 55},
															   {"def2-mtzvpp", 103},
															   {"def2-svp", 86}};
	for (InputProgram program : {InputProgram::Metalquicha, InputProgram::Terco})
		for (const auto & [basis, z] : highest) {
			CHECK(!Has(remarks(program, basis, z), "may not cover"));
			CHECK(Has(remarks(program, basis, z + 1), "may not cover"));
		}
	CHECK(remarks(InputProgram::Metalquicha, "my-basis", 92).empty());
}

/// terco's angular momentum limits, by element; metalquicha has none.
void TestAngularMomentumRemarks() {
	const auto remarks = [](InputProgram program, const char * basis, int element) {
		Job job = Make(program);
		job.input.basis = basis;
		job.geometry = Hydride(element);
		return Sentences(job, false);
	};
	// Basis, an element with functions beyond d, and one without.
	struct Sample {
		const char * basis;
		int inside;
		const char * symbol;
		int outside;
	};
	const Sample orbital[] = {{"def2-svp", 26, "Fe", 31}, // the gap after Zn
							  {"DEF2-SVP", 48, "Cd", 49},  {"def2-sv(p)", 54, "Xe", 55},
							  {"def2-tzvp", 8, "O", 11},   {"cc-pvdz", 21, "Sc", 20},
							  {"6-31g*", 30, "Zn", 31},    {"cc-pvtz", 6, "C", 19},
							  {"6-31g(2df,p)", 3, "Li", 2}};
	for (const Sample & sample : orbital) {
		const std::string got = remarks(InputProgram::Terco, sample.basis, sample.inside);
		CHECK(Has(got, std::string("functions for ") + sample.symbol + "."));
		CHECK(Has(got, "TERCO_LMAX"));
		CHECK(!Has(remarks(InputProgram::Terco, sample.basis, sample.outside), "TERCO_LMAX"));
		CHECK(!Has(remarks(InputProgram::Metalquicha, sample.basis, sample.inside), "TERCO"));
	}
	CHECK(!Has(remarks(InputProgram::Terco, "def2-tzvp", 1), "TERCO"));

	// Fitting sets: of the correlation step, and of the density-fitted SCF.
	const Sample fitting[] = {
		{"def2-universal-jkfit", 53, "I", 37}, {"def2-universal-jkfit", 36, "Kr", 20},
		{"cc-pvqz-jkfit", 8, "O", 10},         {"cc-pvtz-rifit", 26, "Fe", 8},
		{"cc-pvqz-rifit", 8, "O", 19},         {"def2-qzvpp-rifit", 6, "C", 11}};
	for (const bool correlation : {false, true})
		for (const Sample & sample : fitting) {
			const auto with = [&](int element) {
				Job job = Make(InputProgram::Terco);
				job.input.basis = "3-21g";
				job.geometry = Hydride(element);
				if (correlation) {
					job.input.method = InputMethod::RiMp2;
					job.input.correlation.fittingBasis = sample.basis;
				} else {
					job.input.scf.densityFitted = true;
					job.input.scf.fittingBasis = sample.basis;
				}
				return Sentences(job, false);
			};
			const std::string got = with(sample.inside);
			CHECK(Has(got, std::string("functions for ") + sample.symbol + "."));
			CHECK(Has(got, "TERCO_DF_LMAX_AUX"));
			CHECK(!Has(with(sample.outside), "TERCO"));
		}
	// Never beyond g, and a fit that does not run.
	Job job = Make(InputProgram::Terco);
	job.input.basis = "3-21g";
	job.geometry = Hydride(26);
	job.input.correlation.fittingBasis = "cc-pvtz-rifit";
	job.input.scf.fittingBasis = "cc-pvtz-jkfit";
	CHECK(!Has(Sentences(job, false), "TERCO"));
	job.input.scf.densityFitted = true;
	CHECK(!Has(Sentences(job, false), "TERCO"));

	// Each element once.
	job = Make(InputProgram::Terco);
	job.geometry = {{26, 26, 8}, {0, 0, 0, 0, 0, 2, 0, 0, 4}};
	CHECK(Has(Sentences(job, false), "functions for Fe."));
}

/// Options set but not applicable must not appear.
void TestAbsent() {
	for (InputProgram program : {InputProgram::Metalquicha, InputProgram::Terco}) {
		Job job = Make(program);
		ProgramInput & in = job.input;
		in.optimization.maxSteps = 5;
		in.optimization.gradientTolerance = 1e-3;
		in.thermochemistry = {400.0, 3.0, 4};
		in.excitedStates.count = 9;
		in.correlation.frozenCore = false;
		in.solvation.dielectric = 10.0;
		const std::string text = Text(job);
		Same(text, program == InputProgram::Terco ? kTercoPlain : kMqcPlain, __LINE__);
		for (const char * absent :
			 {"functional", "max_steps", "temperature", "excited", "tddft", "correlation",
			  "auxiliary", "aux_basis", "pcm", "solvation", "properties", "keywords"})
			CHECK(!Has(text, absent));
	}
}

// --- Rules -----------------------------------------------------------------

struct Rule {
	const char * name;
	InputProgram program;
	Change refused;        ///< gives a blocking issue ...
	const char * sentence; ///< ... containing this
	Change allowed;        ///< the nearest change that blocks nothing
};

const double kNaN = std::numeric_limits<double>::quiet_NaN();

void Dft(Job & j, const char * functional) {
	j.input.method = InputMethod::Dft;
	j.input.functional = functional;
}
void Solvate(Job & j) { j.input.solvation.model = InputSolvation::Cpcm; }
void Open(Job & j) { j.input.multiplicity = 3; }
void Excite(Job & j) { j.input.excitedStates.enabled = true; }
void Task(Job & j, InputTask task) { j.input.task = task; }
void Method(Job & j, InputMethod method) { j.input.method = method; }
void Gradient(Job & j) { Task(j, InputTask::Gradient); }
void Frequencies(Job & j) { Task(j, InputTask::Frequencies); }

std::vector<Rule> CommonRules(InputProgram p) {
	const auto none = [](Job &) {};
	return {
		{"no atoms", p, [](Job & j) { j.geometry = {}; }, "no atoms", none},
		{"element 0", p, [](Job & j) { j.geometry.elements[1] = 0; }, "not a chemical element",
		 none},
		{"element 110", p, [](Job & j) { j.geometry.elements[0] = 110; }, "not a chemical element",
		 [](Job & j) { j.geometry.elements[0] = 108; }},
		{"short geometry", p, [](Job & j) { j.geometry.coordinates.pop_back(); },
		 "three coordinates", none},
		{"NaN coordinate", p, [](Job & j) { j.geometry.coordinates[0] = kNaN; }, "not a number",
		 none},
		{"parity", p, [](Job & j) { j.input.multiplicity = 2; }, "cannot have multiplicity",
		 [](Job & j) {
			 j.input.multiplicity = 2;
			 j.input.charge = 1;
		 }},
		{"multiplicity 0", p, [](Job & j) { j.input.multiplicity = 0; }, "1 (singlet)", none},
		{"too many unpaired", p, [](Job & j) { j.input.multiplicity = 13; },
		 "more unpaired electrons", [](Job & j) { j.input.multiplicity = 11; }},
		{"no electrons", p, [](Job & j) { j.input.charge = 10; }, "no electrons",
		 [](Job & j) { j.input.charge = 8; }},
		{"absurd anion", p, [](Job & j) { j.input.charge = std::numeric_limits<long>::min(); },
		 "more electrons", [](Job & j) { j.input.charge = -10; }},
		{"empty basis", p, [](Job & j) { j.input.basis.clear(); }, "Choose a basis",
		 [](Job & j) { j.input.basis = "x"; }},
		{"empty functional", p, [](Job & j) { Dft(j, ""); }, "Choose a density functional",
		 [](Job & j) { Dft(j, "pbe"); }},
		{"scf iterations", p, [](Job & j) { j.input.scf.maxIterations = 0; }, "SCF iterations",
		 [](Job & j) { j.input.scf.maxIterations = 1; }},
		{"scf tolerance", p, [](Job & j) { j.input.scf.energyTolerance = 0.0; },
		 "SCF energy tolerance", [](Job & j) { j.input.scf.energyTolerance = 1e-12; }},
		{"scf tolerance NaN", p, [](Job & j) { j.input.scf.energyTolerance = kNaN; },
		 "SCF energy tolerance", none},
		{"dielectric", p,
		 [](Job & j) {
			 Solvate(j);
			 j.input.solvation.dielectric = 0.9;
		 },
		 "dielectric",
		 [](Job & j) {
			 Solvate(j);
			 j.input.solvation.dielectric = 1.0;
		 }},
		{"dielectric NaN", p,
		 [](Job & j) {
			 Solvate(j);
			 j.input.solvation.dielectric = kNaN;
		 },
		 "dielectric", [](Job & j) { j.input.solvation.dielectric = kNaN; }},
		{"opt steps", p,
		 [](Job & j) {
			 Task(j, InputTask::Optimize);
			 j.input.optimization.maxSteps = 0;
		 },
		 "optimization steps", [](Job & j) { j.input.optimization.maxSteps = 0; }},
		{"opt tolerance", p,
		 [](Job & j) {
			 Task(j, InputTask::Optimize);
			 j.input.optimization.gradientTolerance = -1.0;
		 },
		 "gradient tolerance",
		 [](Job & j) {
			 Task(j, InputTask::Optimize);
			 j.input.optimization.gradientTolerance = 1e-5;
		 }},
		{"temperature", p,
		 [](Job & j) {
			 Frequencies(j);
			 j.input.thermochemistry.temperature = 0.0;
		 },
		 "temperature", [](Job & j) { j.input.thermochemistry.temperature = 0.0; }},
		{"pressure", p,
		 [](Job & j) {
			 Frequencies(j);
			 j.input.thermochemistry.pressure = kNaN;
		 },
		 "pressure", Frequencies},
		{"symmetry number", p,
		 [](Job & j) {
			 Frequencies(j);
			 j.input.thermochemistry.symmetryNumber = 0;
		 },
		 "symmetry number", Frequencies},
		{"state count", p,
		 [](Job & j) {
			 Excite(j);
			 j.input.excitedStates.count = 0;
		 },
		 "at least one excited",
		 [](Job & j) {
			 Excite(j);
			 j.input.excitedStates.count = 1;
		 }},
		{"RI fitting basis", p,
		 [](Job & j) {
			 Method(j, InputMethod::RiMp2);
			 j.input.correlation.fittingBasis.clear();
		 },
		 "auxiliary basis", [](Job & j) { Method(j, InputMethod::RiMp2); }},
		{"SCF fitting basis", p,
		 [](Job & j) {
			 j.input.scf.densityFitted = true;
			 j.input.scf.fittingBasis.clear();
		 },
		 "fitting basis", [](Job & j) { j.input.scf.fittingBasis.clear(); }},
	};
}

std::vector<Rule> MqcRules() {
	const InputProgram p = InputProgram::Metalquicha;
	const auto none = [](Job &) {};
	std::vector<Rule> rules = {
		{"opt+freq", p, [](Job & j) { Task(j, InputTask::OptimizeAndFrequencies); },
		 "optimization first", [](Job & j) { Task(j, InputTask::Optimize); }},
		{"ccsd gradient", p,
		 [](Job & j) {
			 Method(j, InputMethod::Ccsd);
			 Gradient(j);
		 },
		 "conventional coupled cluster", [](Job & j) { Method(j, InputMethod::Ccsd); }},
		{"ccsd(t) gradient", p,
		 [](Job & j) {
			 Method(j, InputMethod::CcsdT);
			 Gradient(j);
		 },
		 "conventional coupled cluster",
		 [](Job & j) {
			 Method(j, InputMethod::RiCcsdT);
			 Gradient(j);
		 }},
		{"ri-ccsd open", p,
		 [](Job & j) {
			 Method(j, InputMethod::RiCcsd);
			 Open(j);
		 },
		 "closed shell", [](Job & j) { Method(j, InputMethod::RiCcsd); }},
		{"ri-ccsd(t) df gradient", p,
		 [](Job & j) {
			 Method(j, InputMethod::RiCcsdT);
			 Gradient(j);
			 j.input.scf.densityFitted = true;
		 },
		 "density-fitted SCF",
		 [](Job & j) {
			 Method(j, InputMethod::RiCcsdT);
			 j.input.scf.densityFitted = true;
		 }},
		{"mp2 open gradient", p,
		 [](Job & j) {
			 Method(j, InputMethod::Mp2);
			 Open(j);
			 Gradient(j);
		 },
		 "open-shell MP2",
		 [](Job & j) {
			 Method(j, InputMethod::RiMp2);
			 Open(j);
			 Gradient(j);
		 }},
		{"solvated gradient", p,
		 [](Job & j) {
			 Solvate(j);
			 Gradient(j);
		 },
		 "only energies in solvent", [](Job & j) { Solvate(j); }},
		{"solvated cc", p,
		 [](Job & j) {
			 Method(j, InputMethod::RiCcsd);
			 Solvate(j);
		 },
		 "solvate coupled cluster",
		 [](Job & j) {
			 Method(j, InputMethod::RiMp2);
			 Solvate(j);
		 }},
		{"solvated double hybrid", p,
		 [](Job & j) {
			 Dft(j, "B2PLYP");
			 Solvate(j);
		 },
		 "solvate a double hybrid",
		 [](Job & j) {
			 Dft(j, "b3lyp");
			 Solvate(j);
		 }},
		{"GFN iefpcm", p,
		 [](Job & j) {
			 Method(j, InputMethod::Gfn2Xtb);
			 j.input.solvation.model = InputSolvation::Iefpcm;
		 },
		 "IEF-PCM",
		 [](Job & j) {
			 Method(j, InputMethod::Gfn1Xtb);
			 Solvate(j);
			 Task(j, InputTask::Optimize);
		 }},
		{"double hybrid open gradient", p,
		 [](Job & j) {
			 Dft(j, "mpw2-plyp");
			 Gradient(j);
			 Open(j);
			 j.input.correlation.frozenCore = false;
		 },
		 "open-shell double hybrid",
		 [](Job & j) {
			 Dft(j, "mpw2-plyp");
			 Gradient(j);
			 j.input.correlation.frozenCore = false;
		 }},
		{"double hybrid frozen core", p,
		 [](Job & j) {
			 Dft(j, "b2gp-plyp");
			 Gradient(j);
		 },
		 "all electrons", [](Job & j) { Dft(j, "b2gp-plyp"); }},
		{"meta open gradient", p,
		 [](Job & j) {
			 Dft(j, "TPSS");
			 Open(j);
			 Gradient(j);
		 },
		 "open shells with meta-GGA",
		 [](Job & j) {
			 Dft(j, "TPSS");
			 Open(j);
		 }},
		{"range separated open gradient", p,
		 [](Job & j) {
			 Dft(j, "CAM-B3LYP");
			 Open(j);
			 Gradient(j);
		 },
		 "range-separated",
		 [](Job & j) {
			 Dft(j, "b3lyp");
			 Open(j);
			 Gradient(j);
		 }},
		{"excited gradient", p,
		 [](Job & j) {
			 Excite(j);
			 Gradient(j);
		 },
		 "Energy run", Excite},
		{"excited mp2", p,
		 [](Job & j) {
			 Excite(j);
			 Method(j, InputMethod::Mp2);
		 },
		 "Hartree-Fock or DFT", Excite},
		{"excited df", p,
		 [](Job & j) {
			 Excite(j);
			 j.input.scf.densityFitted = true;
		 },
		 "density fitting", Excite},
		{"excited solvated", p,
		 [](Job & j) {
			 Excite(j);
			 Solvate(j);
		 },
		 "solvation", Excite},
	};
	for (const char * name : {"tpssh", "m062x", "bp86", "cam_b3lyp", "svwn_rpa"})
		rules.push_back({"functional metalquicha does not know", p,
						 [name](Job & j) { Dft(j, name); }, "by that name",
						 [](Job & j) { Dft(j, "BH&HLYP"); }});
	// Open shells over a density-fitted SCF.
	const auto openFitted = [](Job & j) {
		Open(j);
		j.input.scf.densityFitted = true;
	};
	for (InputMethod method : {InputMethod::Ccsd, InputMethod::CcsdT})
		rules.push_back({"open df coupled cluster", p,
						 [openFitted, method](Job & j) {
							 openFitted(j);
							 Method(j, method);
						 },
						 "open-shell coupled cluster with a density-fitted",
						 [method](Job & j) {
							 Open(j);
							 Method(j, method);
						 }});
	rules.push_back({"open df double hybrid", p,
					 [openFitted](Job & j) {
						 openFitted(j);
						 Dft(j, "b2plyp");
					 },
					 "open-shell double hybrid with a density-fitted",
					 [](Job & j) {
						 Open(j);
						 Dft(j, "b2plyp");
					 }});
	rules.push_back({"open df ri-mp2 gradient", p,
					 [openFitted](Job & j) {
						 openFitted(j);
						 Method(j, InputMethod::RiMp2);
						 Gradient(j);
					 },
					 "Open-shell RI-MP2",
					 [openFitted](Job & j) {
						 openFitted(j);
						 Method(j, InputMethod::RiMp2);
					 }});
	for (InputMethod method : {InputMethod::HartreeFock, InputMethod::Dft, InputMethod::Mp2})
		rules.push_back({"open df allowed", p,
						 [openFitted](Job & j) {
							 openFitted(j);
							 Method(j, InputMethod::CcsdT);
						 },
						 "density-fitted",
						 [openFitted, method](Job & j) {
							 openFitted(j);
							 Method(j, method);
							 if (method != InputMethod::Mp2) Gradient(j);
						 }});
	for (const char * functional : {"b2plyp", "m06l", "wb97x-v", "b97mv"}) {
		rules.push_back({"excited functional", p,
						 [functional](Job & j) {
							 Excite(j);
							 Dft(j, functional);
						 },
						 "meta-GGA or VV10",
						 [](Job & j) {
							 Excite(j);
							 Dft(j, "wb97x");
						 }});
	}
	const std::vector<std::pair<Change, const char *>> properties = {
		{[](Job & j) { j.input.properties.nmrShielding = true; }, "NMR shielding"},
		{[](Job & j) { j.input.properties.spinSpinCoupling = true; }, "Spin-spin"},
		{[](Job & j) { j.input.properties.polarizability = true; }, "Polarizability"},
		{[](Job & j) {
			 j.input.properties.raman = true;
			 Frequencies(j);
		 },
		 "Raman"}};
	for (const auto & [ask, name] : properties) {
		const Change set = ask;
		const Change dft = [set](Job & j) {
			set(j);
			Dft(j, "pbe");
		};
		for (InputMethod method : {InputMethod::Mp2, InputMethod::Gfn2Xtb})
			rules.push_back({"property method", p,
							 [set, method](Job & j) {
								 set(j);
								 Method(j, method);
							 },
							 name, dft});
		rules.push_back({"property open shell", p,
						 [set](Job & j) {
							 set(j);
							 Open(j);
						 },
						 name, set});
		rules.push_back({"property df", p,
						 [set](Job & j) {
							 set(j);
							 j.input.scf.densityFitted = true;
						 },
						 name, set});
	}
	rules.push_back({"polarizability solvated", p,
					 [](Job & j) {
						 j.input.properties.polarizability = true;
						 Solvate(j);
					 },
					 "Polarizability does not work with solvation",
					 [](Job & j) {
						 j.input.properties.nmrShielding = true;
						 Solvate(j);
					 }});
	const Change raman = [](Job & j) {
		j.input.properties.raman = true;
		Frequencies(j);
	};
	rules.push_back({"raman energy", p, [](Job & j) { j.input.properties.raman = true; },
					 "frequency calculation", raman});
	rules.push_back({"raman double hybrid", p,
					 [raman](Job & j) {
						 raman(j);
						 Dft(j, "b2plyp");
						 j.input.correlation.frozenCore = false;
					 },
					 "Raman intensities do not work with a double hybrid", raman});
	rules.push_back({"raman solvated", p,
					 [raman](Job & j) {
						 raman(j);
						 Solvate(j);
					 },
					 "Raman intensities do not work with solvation", raman});
	rules.push_back({"DF with RI", p,
					 [](Job & j) {
						 Method(j, InputMethod::RiMp2);
						 j.input.correlation.fittingBasis.clear();
					 },
					 "auxiliary",
					 [none](Job & j) {
						 Method(j, InputMethod::RiMp2);
						 j.input.scf.densityFitted = true;
						 j.input.scf.fittingBasis.clear(); // one aux_basis: the RI one
						 none(j);
					 }});
	return rules;
}

std::vector<Rule> TercoRules() {
	const InputProgram p = InputProgram::Terco;
	std::vector<Rule> rules;
	for (InputMethod method : {InputMethod::Mp2, InputMethod::Ccsd, InputMethod::CcsdT,
							   InputMethod::Gfn1Xtb, InputMethod::Gfn2Xtb})
		rules.push_back({"method not offered", p, [method](Job & j) { Method(j, method); },
						 "does not have this method",
						 [](Job & j) { Method(j, InputMethod::RiMp2); }});
	const auto add = [&rules](const char * name, Change refused, const char * sentence,
							  Change allowed) {
		rules.push_back({name, p, std::move(refused), sentence, std::move(allowed)});
	};
	const Change none = [](Job &) {};
	add("nmr", [](Job & j) { j.input.properties.nmrShielding = true; }, "NMR", none);
	add(
		"spin-spin", [](Job & j) { j.input.properties.spinSpinCoupling = true; }, "spin-spin",
		none);
	add("raman", [](Job & j) { j.input.properties.raman = true; }, "Raman", none);
	for (ExcitedStateSpin spin : {ExcitedStateSpin::Triplet, ExcitedStateSpin::Both})
		add(
			"spin",
			[spin](Job & j) {
				Excite(j);
				j.input.excitedStates.spin = spin;
			},
			"singlet", Excite);
	for (const char * name : {"cam-b3lyp", "M06-L", "m06-2x", "b97m-v", "hse06", "wb97xd"})
		add(
			"functional terco refuses", [name](Job & j) { Dft(j, name); }, "terco",
			[](Job & j) { Dft(j, "m06l"); });

	// Open shells: energies only with a correlation step.
	const std::vector<Change> correlated = {[](Job & j) { Method(j, InputMethod::RiMp2); },
											[](Job & j) { Method(j, InputMethod::RiCcsd); },
											[](Job & j) { Method(j, InputMethod::RiCcsdT); },
											[](Job & j) { Dft(j, "b2plyp"); }};
	for (const Change & set : correlated) {
		add(
			"open correlated gradient",
			[set](Job & j) {
				set(j);
				Open(j);
				Gradient(j);
			},
			"open shells",
			[set](Job & j) {
				set(j);
				Open(j);
			});
		add(
			"solvated correlated gradient",
			[set](Job & j) {
				set(j);
				Solvate(j);
				Gradient(j);
			},
			"energies in solvent",
			[set](Job & j) {
				set(j);
				Solvate(j);
			});
	}
	// RI coupled cluster over a density-fitted SCF gives energies only, however
	// large the basis; RI-MP2 and double hybrids are in TestFittedCorrelation.
	for (InputMethod method : {InputMethod::RiCcsd, InputMethod::RiCcsdT})
		for (InputTask task : {InputTask::Gradient, InputTask::Optimize})
			add(
				"df coupled cluster",
				[method, task](Job & j) {
					Method(j, method);
					j.input.scf.densityFitted = true;
					Task(j, task);
				},
				"density fitting",
				[method](Job & j) {
					Method(j, method);
					j.input.scf.densityFitted = true;
				});
	for (InputMethod method : {InputMethod::RiCcsd, InputMethod::RiCcsdT})
		add(
			"cc frequencies",
			[method](Job & j) {
				Method(j, method);
				Frequencies(j);
			},
			"coupled cluster frequencies",
			[method](Job & j) {
				Method(j, method);
				Task(j, InputTask::Optimize);
			});
	add(
		"solvated frequencies",
		[](Job & j) {
			Solvate(j);
			Task(j, InputTask::OptimizeAndFrequencies);
		},
		"frequencies in solvent",
		[](Job & j) {
			Solvate(j);
			Task(j, InputTask::Optimize);
		});
	add(
		"df open",
		[](Job & j) {
			Open(j);
			j.input.scf.densityFitted = true;
		},
		"closed shell", Open);
	add(
		"df range separated",
		[](Job & j) {
			Dft(j, "wb97x-v");
			j.input.scf.densityFitted = true;
		},
		"range-separated",
		[](Job & j) {
			Dft(j, "pbe");
			j.input.scf.densityFitted = true;
		});

	const Change polar = [](Job & j) {
		j.input.properties.polarizability = true;
		j.input.basis = "6-31g*";
	};
	const auto polarRule = [&add, polar](const char * name, Change extra, const char * sentence) {
		add(
			name,
			[polar, extra](Job & j) {
				polar(j);
				extra(j);
			},
			sentence, polar);
	};
	polarRule("polar correlated", [](Job & j) { Method(j, InputMethod::RiMp2); }, "Hartree-Fock");
	for (const char * name : {"b2plyp", "wb97x", "tpss"})
		polarRule("polar functional", [name](Job & j) { Dft(j, name); }, "no polarizability");
	polarRule("polar df", [](Job & j) { j.input.scf.densityFitted = true; }, "density fitting");
	polarRule("polar solvated", Solvate, "solvation");
	polarRule(
		"polar open dft",
		[](Job & j) {
			Dft(j, "pbe");
			Open(j);
		},
		"open-shell");
	add(
		"polar open hf",
		[](Job & j) {
			j.input.properties.polarizability = true;
			j.input.basis = "def2-svp";
			Open(j);
		},
		"Cartesian",
		[polar](Job & j) {
			polar(j);
			Open(j);
		});
	for (const char * basis : {"def2-svp", "cc-pvdz", "6-31g(2df,p)", "6-311g"})
		add(
			"polar spherical",
			[basis](Job & j) {
				j.input.properties.polarizability = true;
				j.input.basis = basis;
			},
			"tick Cartesian",
			[basis](Job & j) {
				j.input.properties.polarizability = true;
				j.input.basis = basis;
				j.input.cartesianBasis = true;
			});
	for (const char * basis :
		 {"STO-3G", "3-21g", "6-31g", "6-31+g*", "6-31++G**", "6-31g**", "6-31++g"})
		add(
			"polar stored cartesian",
			[](Job & j) {
				j.input.properties.polarizability = true;
				j.input.basis = "def2-svp";
			},
			"Cartesian",
			[basis](Job & j) {
				j.input.properties.polarizability = true;
				j.input.basis = basis;
			});

	add(
		"excited open",
		[](Job & j) {
			Excite(j);
			Open(j);
		},
		"closed shell", Excite);
	add(
		"excited correlated",
		[](Job & j) {
			Excite(j);
			Method(j, InputMethod::RiMp2);
		},
		"correlated", Excite);
	for (const char * name : {"b2plyp", "tpss", "wb97x", "wb97m-v"})
		add(
			"excited functional",
			[name](Job & j) {
				Excite(j);
				Dft(j, name);
			},
			"global hybrid",
			[](Job & j) {
				Excite(j);
				Dft(j, "b3lyp");
			});
	add(
		"excited solvated",
		[](Job & j) {
			Excite(j);
			Solvate(j);
		},
		"solvent", Excite);
	add(
		"excited frequencies",
		[](Job & j) {
			Excite(j);
			Frequencies(j);
		},
		"excited-state frequencies",
		[](Job & j) {
			Excite(j);
			Task(j, InputTask::Optimize);
		});
	add(
		"excited df gradient",
		[](Job & j) {
			Excite(j);
			j.input.scf.densityFitted = true;
			Gradient(j);
		},
		"energies only",
		[](Job & j) {
			Excite(j);
			j.input.scf.densityFitted = true;
		});
	for (long target : {0L, 4L})
		add(
			"target root",
			[target](Job & j) {
				Excite(j);
				Gradient(j);
				j.input.excitedStates.target = target;
			},
			"state to follow",
			[](Job & j) {
				Excite(j);
				Gradient(j);
				j.input.excitedStates.target = 3;
			});
	return rules;
}

std::vector<Rule> HeavyElementRules() {
	std::vector<Rule> rules;
	const InputProgram mqc = InputProgram::Metalquicha, terco = InputProgram::Terco;
	const Change hi = [](Job & j) { j.geometry = HydrogenIodide(); };
	// HI with a correlated method: the neighbours have the frozen core off, or
	// an element below the potential.
	const auto frozen = [&rules, hi](InputProgram p, const Change & set, InputTask task) {
		const Change with = [set, task](Job & j) {
			set(j);
			Task(j, task);
		};
		const Change heavy = [hi, with](Job & j) {
			hi(j);
			with(j);
		};
		rules.push_back({"ECP frozen core", p, heavy, "frozen core off", [heavy](Job & j) {
							 heavy(j);
							 j.input.correlation.frozenCore = false;
						 }});
		// metalquicha's double hybrid gradient rules apply with any element.
		if (task == InputTask::Energy)
			rules.push_back(
				{"frozen core without ECP", p, heavy, "frozen core off", [with](Job & j) {
					 j.geometry = Hydride(35);
					 with(j);
				 }});
	};
	for (InputMethod method : {InputMethod::Mp2, InputMethod::RiMp2, InputMethod::Ccsd,
							   InputMethod::RiCcsd, InputMethod::CcsdT, InputMethod::RiCcsdT})
		frozen(mqc, [method](Job & j) { Method(j, method); }, InputTask::Energy);
	frozen(mqc, [](Job & j) { Dft(j, "b2plyp"); }, InputTask::Energy);
	frozen(mqc, [](Job & j) { Method(j, InputMethod::RiMp2); }, InputTask::Gradient);
	frozen(terco, [](Job & j) { Method(j, InputMethod::RiMp2); }, InputTask::Energy);
	frozen(terco, [](Job & j) { Dft(j, "b2plyp"); }, InputTask::Energy);

	const std::vector<Change> properties = {
		[](Job & j) { j.input.properties.nmrShielding = true; },
		[](Job & j) { j.input.properties.spinSpinCoupling = true; },
		[](Job & j) { j.input.properties.polarizability = true; },
		[](Job & j) {
			j.input.properties.raman = true;
			Frequencies(j);
		}};
	for (const Change & set : properties)
		rules.push_back({"ECP property", mqc,
						 [hi, set](Job & j) {
							 hi(j);
							 set(j);
						 },
						 "with an effective core potential",
						 [set](Job & j) {
							 j.geometry = Hydride(35);
							 set(j);
						 }});

	for (InputMethod method : {InputMethod::RiCcsd, InputMethod::RiCcsdT})
		rules.push_back({"ECP coupled cluster", terco,
						 [hi, method](Job & j) {
							 hi(j);
							 Method(j, method);
							 j.input.correlation.frozenCore = false;
						 },
						 "coupled cluster with an effective core",
						 [method](Job & j) {
							 j.geometry = Hydride(35);
							 Method(j, method);
						 }});
	for (InputTask task : {InputTask::Gradient, InputTask::Optimize})
		rules.push_back({"ECP excited gradient", terco,
						 [hi, task](Job & j) {
							 hi(j);
							 Excite(j);
							 Task(j, task);
						 },
						 "excited-state gradient",
						 [hi](Job & j) {
							 hi(j);
							 Excite(j);
						 }});

	const auto solvated = [](int element) {
		return Change([element](Job & j) {
			j.geometry = Hydride(element);
			Solvate(j);
		});
	};
	rules.push_back({"radius mqc", mqc, solvated(19), "radius for K", solvated(18)});
	rules.push_back({"radius terco", terco, solvated(21), "radius for Sc", solvated(20)});
	rules.push_back({"radius xtb", mqc, solvated(53), "radius for I", [](Job & j) {
						 j.geometry = HydrogenIodide();
						 Solvate(j);
						 Method(j, InputMethod::Gfn2Xtb);
					 }});
	return rules;
}

/// terco's memory error with a density-fitted RI-MP2 or double hybrid when there
/// are more electrons than basis functions (its issue 376).
void TestFittedCorrelation() {
	const InputGeometry water = Water();
	const InputGeometry hf = {{9, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.92}};
	const InputGeometry hcl = {{17, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.27}};
	const InputGeometry cl2 = {{17, 17}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.99}};
	const InputGeometry hbr = {{35, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.41}};
	const InputGeometry f2 = {{9, 9}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.41}};
	const InputGeometry ge2h2 = {{32, 32, 1, 1},
								 {0.0, 0.0, 0.0, 0.0, 0.0, 2.3, 0.0, 1.5, 0.0, 0.0, 1.5, 2.3}};
	const auto blocked = [](const InputGeometry & geometry, const char * basis,
							const Change & change) {
		Job job = Make(InputProgram::Terco);
		job.geometry = geometry;
		job.input.basis = basis;
		job.input.method = InputMethod::RiMp2;
		job.input.scf.densityFitted = true;
		job.input.task = InputTask::Gradient;
		change(job);
		const std::string got = Sentences(job, true);
		if (!got.empty()) CHECK(Has(got, "issue 376"));
		return !got.empty();
	};
	const Change riMp2 = [](Job &) {};
	const Change doubleHybrid = [](Job & j) { Dft(j, "b2plyp"); };

	struct Sample {
		const InputGeometry & geometry;
		const char * basis;
		bool crashes;
	};
	const Sample samples[] = {
		{water, "sto-3g", true},    {hf, "sto-3g", true},      {hcl, "6-31g", true},
		{cl2, "6-31g", true},       {cl2, "3-21g", true},      {hbr, "cc-pvdz", true},
		{water, "def2-svp", false}, {f2, "6-31g", false},      {hcl, "6-31g*", false},
		{cl2, "def2-svp", false},   {cl2, "cc-pvdz", false},   {hbr, "def2-svp", false},
		{water, "STO-3G", true},    {water, "my-basis", false}};
	for (const Sample & sample : samples)
		for (const Change & method : {riMp2, doubleHybrid})
			if (blocked(sample.geometry, sample.basis, method) != sample.crashes) {
				std::printf("FAIL  fitted correlation, %s with element %d: expected %s\n",
							sample.basis, sample.geometry.elements.front(),
							sample.crashes ? "a refusal" : "none");
				failures++;
			}

	for (InputTask task :
		 {InputTask::Optimize, InputTask::Frequencies, InputTask::OptimizeAndFrequencies}) {
		const Change run = [task](Job & j) { Task(j, task); };
		CHECK(blocked(water, "sto-3g", run));
		CHECK(!blocked(water, "def2-svp", run));
	}
	const Change energy = [](Job & j) { Task(j, InputTask::Energy); };
	CHECK(!blocked(water, "sto-3g", energy));
	CHECK(!blocked(water, "sto-3g", [](Job & j) { j.input.scf.densityFitted = false; }));
	CHECK(!blocked(water, "sto-3g", [](Job & j) { Method(j, InputMethod::HartreeFock); }));

	// 18 electrons in 18 functions; the dianion has 20.
	CHECK(!blocked(f2, "6-31g", riMp2));
	CHECK(blocked(f2, "6-31g", [](Job & j) { j.input.charge = -2; }));
	// 66 electrons: 64 spherical functions, 68 Cartesian ones.
	CHECK(blocked(ge2h2, "cc-pvdz", riMp2));
	CHECK(!blocked(ge2h2, "cc-pvdz", [](Job & j) { j.input.cartesianBasis = true; }));
	// An element the basis does not have.
	CHECK(!blocked({{53, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.6}}, "6-31g", riMp2));
}

/// A named Cartesian basis is spherical as soon as one atom's shells are.
void TestPolarizabilityFunctions() {
	const InputGeometry hcl = {{17, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.27}};
	const InputGeometry hbr = {{35, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.41}};
	const InputGeometry znh2 = {{30, 1, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.53, 0.0, 0.0, -1.53}};
	const auto blocked = [](const InputGeometry & geometry, const char * basis, bool cartesian) {
		Job job = Make(InputProgram::Terco);
		job.geometry = geometry;
		job.input.basis = basis;
		job.input.cartesianBasis = cartesian;
		job.input.properties.polarizability = true;
		const std::string got = Sentences(job, true);
		if (!got.empty()) CHECK(Has(got, "tick Cartesian"));
		return !got.empty();
	};
	CHECK(blocked(hbr, "sto-3g", false));
	CHECK(!blocked(hbr, "sto-3g", true));
	CHECK(blocked(znh2, "6-31g*", false));
	CHECK(blocked(znh2, "6-31G**", false));
	CHECK(!blocked(hcl, "sto-3g", false));
	CHECK(!blocked(hcl, "6-31g*", false));
	CHECK(!blocked(hbr, "6-31g*", false));
	CHECK(!blocked(znh2, "3-21g", false));
}

// --- The optimizer and the Hessian -------------------------------------------

/// The optimization settings of the file; "" when there are none.
std::string OptimizerText(const Job & job) {
	const std::string text = Text(job);
	const bool terco = job.input.program == InputProgram::Terco;
	const std::string open = terco ? "[opt]\n" : "\"optimization\": {\n";
	const std::size_t from = text.find(open);
	if (from == std::string::npos) return std::string();
	const std::size_t start = from + open.size();
	return text.substr(start, text.find(terco ? "\n\n" : "\n    }", start) - start);
}

void TestOptimizerText() {
	using Optimization = ProgramInput::Optimization;
	const auto same = [](InputProgram program, const std::function<void(Optimization &)> & set,
						 const char * expected, int line) {
		Job job = Make(program);
		job.input.task = InputTask::Optimize;
		set(job.input.optimization);
		if (!Sentences(job, true).empty()) {
			std::printf("FAIL  line %d: refused:\n%s", line, Sentences(job, true).c_str());
			failures++;
		}
		Same(OptimizerText(job), expected, line);
		// Of an optimization only.
		job.input.task = InputTask::Gradient;
		Same(OptimizerText(job), "", line);
	};
	const InputProgram mqc = InputProgram::Metalquicha, terco = InputProgram::Terco;

	for (InputProgram program : {mqc, terco}) same(program, [](Optimization &) {}, "", __LINE__);

	const std::pair<Minimizer, const char *> minimizers[] = {
		{Minimizer::ConjugateGradient, "cg"},  {Minimizer::ConjugateGradientAuto, "cg-auto"},
		{Minimizer::SteepestDescent, "sd"},    {Minimizer::NewtonRaphson, "nr"},
		{Minimizer::DampedDynamics, "damped"}, {Minimizer::Stochastic, "stochastic"},
		{Minimizer::Genetic, "genetic"}};
	for (const auto & [minimizer, word] : minimizers) {
		const auto set = [m = minimizer](Optimization & o) { o.minimizer = m; };
		same(terco, set, (std::string("algorithm = \"") + word + "\"").c_str(), __LINE__);
		if (Offers(mqc, minimizer))
			same(mqc, set, (std::string("      \"algorithm\": \"") + word + "\"").c_str(),
				 __LINE__);
	}
	CHECK(!Offers(mqc, Minimizer::Stochastic) && !Offers(mqc, Minimizer::Genetic));

	const std::pair<OptimizationCoordinates, const char *> coordinates[] = {
		{OptimizationCoordinates::Hdlc, "hdlc"},
		{OptimizationCoordinates::HdlcTc, "hdlc-tc"},
		{OptimizationCoordinates::Dlc, "dlc"},
		{OptimizationCoordinates::DlcTc, "dlc-tc"}};
	for (const auto & [system, word] : coordinates) {
		const auto set = [c = system](Optimization & o) { o.coordinates = c; };
		same(terco, set, (std::string("coordinates = \"") + word + "\"").c_str(), __LINE__);
		same(mqc, set, (std::string("      \"coordinates\": \"") + word + "\"").c_str(), __LINE__);
	}

	// terco refuses an algorithm beside a saddle; metalquicha needs one for P-RFO.
	const auto prfo = [](Optimization & o) {
		o.target = OptimizationTarget::TransitionState;
		o.minimizer = Minimizer::SteepestDescent; // not of this target
		o.lineSearch = LineSearch::Scaling;       // nor this
		o.hessianUpdate = HessianUpdate::Bofill;
		o.initialHessian = InitialHessian::DlFind; // not of metalquicha
	};
	same(terco, prfo,
		 "target = \"saddle\"\ninitial_hessian = \"dlfind\"\nhessian_update = \"bofill\"",
		 __LINE__);
	same(mqc, prfo,
		 "      \"target\": \"saddle\",\n      \"algorithm\": \"prfo\",\n"
		 "      \"hessian_update\": \"bofill\"",
		 __LINE__);
	const auto dimer = [prfo](Optimization & o) {
		prfo(o);
		o.saddleMethod = SaddleMethod::Dimer;
	};
	same(terco, dimer, "target = \"saddle\"\nsaddle_method = \"dimer\"", __LINE__);
	same(mqc, dimer, "      \"target\": \"saddle\",\n      \"saddle_method\": \"dimer\"", __LINE__);

	const std::pair<HessianUpdate, const char *> updates[] = {{HessianUpdate::None, "none"},
															  {HessianUpdate::Powell, "powell"},
															  {HessianUpdate::Bfgs, "bfgs"}};
	for (const auto & [update, word] : updates) {
		const auto set = [u = update](Optimization & o) {
			o.minimizer = Minimizer::NewtonRaphson;
			o.hessianUpdate = u;
		};
		const std::string name = word;
		same(terco, set, ("algorithm = \"nr\"\nhessian_update = \"" + name + "\"").c_str(),
			 __LINE__);
		if (Offers(mqc, update))
			same(mqc, set,
				 ("      \"algorithm\": \"nr\",\n      \"hessian_update\": \"" + name + "\"")
					 .c_str(),
				 __LINE__);
		// L-BFGS holds none.
		const auto unused = [u = update](Optimization & o) { o.hessianUpdate = u; };
		for (InputProgram program : {mqc, terco}) same(program, unused, "", __LINE__);
	}
	CHECK(!Offers(mqc, HessianUpdate::Bfgs));

	const std::pair<LineSearch, const char *> searches[] = {
		{LineSearch::EnergyTrust, "energy-trust"},
		{LineSearch::GradientTrust, "gradient-trust"},
		{LineSearch::Scaling, "scaling"}};
	for (const auto & [search, word] : searches) {
		const auto set = [s = search](Optimization & o) { o.lineSearch = s; };
		same(terco, set, (std::string("line_search = \"") + word + "\"").c_str(), __LINE__);
		same(mqc, set, "", __LINE__);
	}

	same(
		terco,
		[](Optimization & o) {
			o.maxSteps = 20;
			o.coordinates = OptimizationCoordinates::Hdlc;
		},
		"max_steps = 20\ncoordinates = \"hdlc\"", __LINE__);
}

void TestOptimizerRules() {
	const auto blocked = [](InputProgram program, const Change & set) {
		Job job = Make(program);
		job.input.task = InputTask::Optimize;
		set(job);
		return Sentences(job, true);
	};
	const auto noted = [](InputProgram program, const Change & set) {
		Job job = Make(program);
		job.input.task = InputTask::Optimize;
		set(job);
		return Sentences(job, false);
	};
	const InputProgram mqc = InputProgram::Metalquicha, terco = InputProgram::Terco;
	const Change prfo = [](Job & j) {
		j.input.optimization.target = OptimizationTarget::TransitionState;
	};
	const Change genetic = [](Job & j) { j.input.optimization.minimizer = Minimizer::Genetic; };
	CHECK(Has(blocked(mqc, genetic), "optimization algorithm"));
	CHECK(Has(noted(terco, genetic), "thousands of gradients"));
	const Change bfgs = [prfo](Job & j) {
		prfo(j);
		j.input.optimization.hessianUpdate = HessianUpdate::Bfgs;
	};
	CHECK(Has(blocked(mqc, bfgs), "Hessian update"));
	CHECK(blocked(terco, bfgs).empty());

	// terco has no coupled cluster or excited-state Hessian to start from.
	const Change newton = [](Job & j) {
		j.input.optimization.minimizer = Minimizer::NewtonRaphson;
	};
	for (const Change & search : {prfo, newton})
		for (const Change & method : {Change([](Job & j) { Method(j, InputMethod::RiCcsd); }),
									  Change([](Job & j) { Excite(j); })}) {
			const Change both = [search, method](Job & j) {
				method(j);
				search(j);
			};
			CHECK(Has(blocked(terco, both), "initial Hessian"));
			CHECK(blocked(terco, [both](Job & j) {
					  both(j);
					  j.input.optimization.initialHessian = InitialHessian::DlFind;
				  }).empty());
			CHECK(blocked(terco, method).empty());
		}

	const auto in = [](const Change & search, OptimizationCoordinates coordinates) {
		return Change([search, coordinates](Job & j) {
			search(j);
			j.input.optimization.coordinates = coordinates;
		});
	};
	CHECK(Has(noted(mqc, prfo), "rotation"));
	CHECK(!Has(noted(terco, prfo), "rotation"));
	CHECK(noted(mqc, in(prfo, OptimizationCoordinates::Hdlc)).empty());
	CHECK(Has(noted(mqc, in(prfo, OptimizationCoordinates::Dlc)), "single connected"));
	CHECK(noted(mqc, newton).empty());
}

void TestHessianMethod() {
	const InputProgram mqc = InputProgram::Metalquicha, terco = InputProgram::Terco;
	const std::string analytic = "[hessian]\nmethod = \"analytic\"\n";
	const auto job = [](InputProgram program, const Change & set) {
		Job made = Make(program);
		made.input.task = InputTask::Frequencies;
		made.input.thermochemistry.symmetryNumber = 2;
		set(made);
		return made;
	};
	const Change plain = [](Job &) {};
	const Change numerical = [](Job & j) { j.input.hessianMethod = HessianMethod::Numerical; };

	CHECK(Has(Text(job(terco, plain)), analytic));
	CHECK(!Has(Text(job(terco, numerical)), "[hessian]"));
	CHECK(!Has(Text(job(mqc, plain)), "\"hessian\""));
	CHECK(Has(Text(job(mqc, numerical)),
			  "\"hessian\": {\n      \"method\": \"semi-numerical\"\n    }"));
	// Of a frequency calculation only.
	for (InputProgram program : {mqc, terco}) {
		const Job other = job(program, [numerical](Job & j) {
			numerical(j);
			j.input.task = InputTask::Optimize;
		});
		CHECK(!Has(Text(other), "hessian"));
	}

	struct Case {
		const char * name;
		InputProgram program;
		Change set;
		const char * without; ///< of the remark; nullptr: analytical
	};
	const auto fitted = [](const Change & set) {
		return Change([set](Job & j) {
			set(j);
			j.input.scf.densityFitted = true;
		});
	};
	const auto dft = [](const char * functional) {
		return Change([functional](Job & j) {
			Dft(j, functional);
			j.input.correlation.frozenCore = false;
		});
	};
	const auto method = [](InputMethod which) {
		return Change([which](Job & j) { Method(j, which); });
	};
	const auto basis = [](int element, const char * name) {
		return Change([element, name](Job & j) {
			j.geometry = Hydride(element);
			j.input.basis = name;
		});
	};
	const Case cases[] = {
		{"hf", terco, plain, nullptr},
		{"open", terco, Open, nullptr},
		{"fitted hf", terco, fitted(plain), nullptr},
		{"vv10", terco, dft("wb97m-v"), nullptr},
		{"ri-mp2", terco, method(InputMethod::RiMp2), nullptr},
		{"double hybrid", terco, dft("b2plyp"), nullptr},
		{"fitted ri-mp2", terco, fitted(method(InputMethod::RiMp2)), "density fitting"},
		{"fitted double hybrid", terco, fitted(dft("b2plyp")), "density fitting"},
		{"ecp", terco, basis(53, "def2-svp"), nullptr},
		{"f functions", terco, basis(26, "def2-tzvp"), nullptr},
		{"g functions", terco, basis(26, "cc-pvtz"), "cc-pvtz has for Fe"},
		{"lanthanide", terco, basis(59, "def2-sv(p)"), "Ce to Lu"},
		{"hf", mqc, plain, nullptr},
		{"fitted hf", mqc, fitted(plain), nullptr},
		{"mp2", mqc, method(InputMethod::Mp2), nullptr},
		{"fitted ri-mp2", mqc, fitted(method(InputMethod::RiMp2)), nullptr},
		{"double hybrid", mqc, dft("b2plyp"), nullptr},
		{"range separated", mqc, dft("wb97x"), nullptr},
		{"fitted range separated", mqc, fitted(dft("wb97x")), "range-separated"},
		{"fitted mp2", mqc, fitted(method(InputMethod::Mp2)), "conventional MP2"},
		{"open", mqc, Open, "open shells"},
		{"gfn", mqc, method(InputMethod::Gfn2Xtb), "GFN"},
		{"ri-ccsd", mqc, method(InputMethod::RiCcsd), "RI coupled cluster"},
		{"ecp", mqc, basis(53, "def2-svp"), "effective core"},
	};
	for (const Case & one : cases) {
		const Job made = job(one.program, one.set);
		const std::string notes = Sentences(made, false);
		const bool noted = Has(notes, "has no analytical Hessian for");
		if (!Sentences(made, true).empty() || noted != (one.without != nullptr) ||
			(one.without && !Has(notes, one.without)) ||
			(one.program == terco && Has(Text(made), analytic) == noted)) {
			std::printf("FAIL  Hessian of %s: %s%s\n", one.name, Sentences(made, true).c_str(),
						notes.c_str());
			failures++;
		}
		// Asked for, it needs no remark.
		const Job asked = job(one.program, [numerical, &one](Job & j) {
			one.set(j);
			numerical(j);
		});
		CHECK(!Has(Sentences(asked, false), "analytical Hessian"));
	}

	const Change raman = [](Job & j) { j.input.properties.raman = true; };
	CHECK(Sentences(job(mqc, raman), true).empty());
	CHECK(Has(Sentences(job(mqc,
							[raman, numerical](Job & j) {
								raman(j);
								numerical(j);
							}),
						true),
			  "Raman intensities need the analytical"));
}

// --- The analyses of the density (metalquicha) -------------------------------

/// The "properties" block of the deck; "" when there is none.
std::string PropertiesText(const Job & job) {
	const std::string json = Text(job);
	const std::size_t from = json.find("  \"properties\""), to = json.find("  \"driver\"");
	return from < to && to != std::string::npos ? json.substr(from, to - from) : std::string();
}

/// The same without spaces and newlines.
std::string Packed(const std::string & text) {
	std::string packed;
	for (char c : text)
		if (c != ' ' && c != '\n') packed += c;
	return packed;
}

void TestAnalysisText() {
	const auto wrote = [](const Change & ask) {
		Job job = Make(InputProgram::Metalquicha);
		ask(job);
		CHECK(Sentences(job, true).empty());
		return Packed(PropertiesText(job));
	};
	const auto is = [&wrote](const Change & ask, const char * expected, int line) {
		Same(wrote(ask), std::string("\"properties\":{") + expected + "},", line);
	};
	const auto fukui = [](PopulationScheme scheme) {
		return Change([scheme](Job & j) {
			j.input.properties.fukui = true;
			j.input.properties.fukuiPopulation = scheme;
		});
	};
	// The program's defaults are not written.
	is(fukui(PopulationScheme::Hirshfeld), R"("fukui":{})", __LINE__);
	is(fukui(PopulationScheme::Chelpg), R"("fukui":{"population":"chelpg"})", __LINE__);
	is(fukui(PopulationScheme::Mulliken), R"("fukui":{"population":"mulliken"})", __LINE__);

	const auto charges = [](PopulationScheme scheme) {
		return Change([scheme](Job & j) {
			j.input.properties.charges = true;
			j.input.properties.chargeScheme = scheme;
		});
	};
	is(charges(PopulationScheme::Mulliken), R"("charges":{})", __LINE__);
	is(charges(PopulationScheme::Lowdin), R"("charges":{"scheme":"lowdin"})", __LINE__);
	is(charges(PopulationScheme::Chelpg), R"("charges":{"scheme":"chelpg"})", __LINE__);
	is(charges(PopulationScheme::Hirshfeld), R"("charges":{"scheme":"hirshfeld"})", __LINE__);
	is(charges(PopulationScheme::Mbis), R"("charges":{"scheme":"mbis"})", __LINE__);

	is([](Job & j) { j.input.properties.bondOrders = true; }, R"("bond_orders":{})", __LINE__);
	is(
		[](Job & j) {
			j.input.properties.bondOrders = true;
			j.input.properties.bondOrderScheme = BondOrderScheme::WibergLowdin;
		},
		R"("bond_orders":{"scheme":"wiberg_lowdin"})", __LINE__);
	is([](Job & j) { j.input.properties.naturalOrbitals = true; }, R"("natural_orbitals":{})",
	   __LINE__);
	is([](Job & j) { j.input.properties.intrinsicOrbitals = true; }, R"("intrinsic_orbitals":{})",
	   __LINE__);
	is(
		[](Job & j) {
			j.input.properties.intrinsicOrbitals = true;
			j.input.properties.intrinsicLocalization = IntrinsicLocalization::PipekMezey;
		},
		R"("intrinsic_orbitals":{"exponent":2})", __LINE__);

	const Change bonding = [](Job & j) { j.input.properties.bondingAnalysis = true; };
	is(bonding, R"("bonding_analysis":{"type":"gms_quao"})", __LINE__);
	is(
		[bonding](Job & j) {
			bonding(j);
			j.input.properties.bondingEnergy = true;
			j.input.properties.bondingMolden = true;
			j.input.properties.bondingCube = true;
		},
		R"("bonding_analysis":{"type":"gms_quao","energy_decomposition":true,"molden":true,)"
		R"("cube":{"single_file":true}})",
		__LINE__);
	// The settings of an analysis that is not asked for are not written.
	CHECK(wrote([](Job & j) {
			  j.input.properties.bondingEnergy = true;
			  j.input.properties.bondingMolden = true;
			  j.input.properties.bondingCube = true;
			  j.input.properties.chargeScheme = PopulationScheme::Mbis;
		  }).empty());

	// The relaxed density: RI-MP2 with something that reads it, and only then.
	const Change relaxed = [](Job & j) {
		Method(j, InputMethod::RiMp2);
		j.input.properties.charges = true;
		j.input.properties.relaxedDensity = true;
	};
	is(relaxed, R"("charges":{},"density":"relaxed")", __LINE__);
	for (InputMethod method : {InputMethod::HartreeFock, InputMethod::Mp2, InputMethod::RiCcsd}) {
		const std::string got = wrote([relaxed, method](Job & j) {
			relaxed(j);
			Method(j, method);
		});
		CHECK(Has(got, "charges") && !Has(got, "density"));
	}
	CHECK(wrote([](Job & j) {
			  Method(j, InputMethod::RiMp2);
			  j.input.properties.relaxedDensity = true;
		  }).empty());

	// The Fukui analysis freezes a core, which it cannot count beyond an ECP.
	Job job = Make(InputProgram::Metalquicha);
	job.geometry = HydrogenIodide();
	job.input.properties.fukui = true;
	job.input.properties.fukuiPopulation = PopulationScheme::Mulliken;
	CHECK(Sentences(job, true).empty());
	CHECK(Has(Packed(Text(job)), R"("correlation":{"freeze_core":false,"n_frozen_core":0})"));
	job.geometry = Water();
	CHECK(!Has(Text(job), "freeze_core"));

	// terco's files do not change.
	job = Make(InputProgram::Terco);
	const std::string plain = Text(job);
	job.input.properties.fukui = true;
	job.input.properties.charges = true;
	job.input.properties.bondingAnalysis = true;
	CHECK(Text(job) == plain);
}

std::vector<Rule> AnalysisRules() {
	const InputProgram p = InputProgram::Metalquicha;
	std::vector<Rule> rules;
	const Change fukui = [](Job & j) { j.input.properties.fukui = true; };
	const Change charges = [](Job & j) { j.input.properties.charges = true; };
	const Change bonds = [](Job & j) { j.input.properties.bondOrders = true; };
	const Change natural = [](Job & j) { j.input.properties.naturalOrbitals = true; };
	const Change intrinsic = [](Job & j) { j.input.properties.intrinsicOrbitals = true; };
	const Change bonding = [](Job & j) { j.input.properties.bondingAnalysis = true; };
	const auto both = [](const Change & first, const Change & second) {
		return Change([first, second](Job & j) {
			first(j);
			second(j);
		});
	};
	const auto add = [&rules](const char * name, Change refused, const char * sentence,
							  Change allowed) {
		rules.push_back({name, p, std::move(refused), sentence, std::move(allowed)});
	};
	const Change gfn = [](Job & j) { Method(j, InputMethod::Gfn2Xtb); };
	for (const Change & ask : {fukui, charges, bonds, natural, intrinsic, bonding}) {
		add("analysis xtb", both(ask, gfn), "not computed with GFN", ask);
		add("analysis frequencies", both(ask, Frequencies), "frequency calculation",
			both(ask, Gradient));
	}

	const Change open = [](Job & j) { Open(j); };
	add("fukui open shell", both(fukui, open), "Fukui indices need a closed shell", fukui);
	add("bonding open shell", both(bonding, open), "Bonding analysis needs a closed shell",
		bonding);
	for (const Change & ask : {charges, bonds, natural, intrinsic}) {
		const Change opened = both(ask, open);
		add("analysis open shell allowed", both(opened, [](Job & j) { j.input.multiplicity = 2; }),
			"cannot have multiplicity", opened);
	}

	for (InputMethod method : {InputMethod::Mp2, InputMethod::Ccsd, InputMethod::RiCcsdT})
		add("natural method", both(natural, [method](Job & j) { Method(j, method); }),
			"Natural orbitals need Hartree-Fock, DFT or RI-MP2", natural);
	for (InputMethod method : {InputMethod::Mp2, InputMethod::RiMp2, InputMethod::Ccsd})
		add("intrinsic method", both(intrinsic, [method](Job & j) { Method(j, method); }),
			"Intrinsic orbitals need Hartree-Fock or DFT",
			both(intrinsic, [](Job & j) { Dft(j, "pbe"); }));

	const Change ri = both(natural, [](Job & j) { Method(j, InputMethod::RiMp2); });
	add("natural RI-MP2 open", both(ri, open), "of RI-MP2 need a closed shell",
		both(natural, open));
	add("natural RI-MP2 solvated", both(ri, Solvate), "of RI-MP2 do not work with solvation",
		both(natural, Solvate));

	const Change relaxed = both(charges, [](Job & j) {
		Method(j, InputMethod::RiMp2);
		j.input.properties.relaxedDensity = true;
	});
	add("relaxed open", both(relaxed, open), "relaxed MP2 density needs a closed shell", relaxed);
	add("relaxed solvated", both(relaxed, Solvate),
		"relaxed MP2 density does not work with solvation", relaxed);
	const Change energy = [](Job & j) {
		j.input.properties.bondingAnalysis = true;
		j.input.properties.bondingEnergy = true;
	};
	add("relaxed energy decomposition", both(relaxed, energy),
		"does not work with the relaxed MP2 density", both(relaxed, bonding));
	add("energy decomposition solvated", both(energy, Solvate),
		"energy decomposition does not work with solvation", both(bonding, Solvate));

	for (PopulationScheme scheme : {PopulationScheme::Lowdin, PopulationScheme::Mbis})
		add("fukui scheme",
			both(fukui, [scheme](Job & j) { j.input.properties.fukuiPopulation = scheme; }),
			"use Hirshfeld, CHELPG or Mulliken", fukui);

	const auto molecule = [](int element) {
		return Change([element](Job & j) { j.geometry = Hydride(element); });
	};
	const auto scheme = [](PopulationScheme of) {
		return Change([of](Job & j) {
			j.input.properties.chargeScheme = of;
			j.input.properties.fukuiPopulation = of;
		});
	};
	const Change hirshfeld = scheme(PopulationScheme::Hirshfeld);
	const Change chelpg = scheme(PopulationScheme::Chelpg);
	const Change mbis = scheme(PopulationScheme::Mbis);
	for (const Change & ask : {charges, fukui}) {
		add("hirshfeld past Kr", both(both(ask, hirshfeld), molecule(37)),
			"Hirshfeld populations cover H to Kr", both(both(ask, hirshfeld), molecule(35)));
		for (int element : {21, 27, 39, 45, 57, 77, 89, 93})
			add("chelpg radius", both(both(ask, chelpg), molecule(element)),
				"no van der Waals radius", both(both(ask, chelpg), molecule(28)));
	}
	add("mbis ECP", both(both(charges, mbis), molecule(37)), "MBIS does not work with",
		both(both(charges, mbis), molecule(35)));

	for (int element : {19, 37})
		add("intrinsic elements", both(intrinsic, molecule(element)),
			"cover H to Kr without potassium", both(intrinsic, molecule(20)));
	add("bonding ECP", both(bonding, molecule(37)), "effective core potential",
		both(bonding, molecule(35)));
	add("bonding past Xe",
		both(bonding,
			 [](Job & j) {
				 j.geometry = Hydride(55);
				 j.input.basis = "sto-3g";
			 }),
		"covers H to Xe", both(bonding, [](Job & j) {
			j.geometry = Hydride(53);
			j.input.basis = "sto-3g";
		}));

	for (const bool cube : {true, false}) {
		const Change files = both(bonding, [cube](Job & j) {
			(cube ? j.input.properties.bondingCube : j.input.properties.bondingMolden) = true;
		});
		add("orbital files optimization",
			both(files, [](Job & j) { Task(j, InputTask::Optimize); }), "written for one geometry",
			both(files, Gradient));
	}
	const Change molden = both(bonding, [](Job & j) { j.input.properties.bondingMolden = true; });
	add("bonding DFT", both(bonding, [](Job & j) { Dft(j, "pbe"); }), "not defined for DFT",
		both(bonding, [](Job & j) { Method(j, InputMethod::Mp2); }));
	add("bonding Cartesian", both(bonding, [](Job & j) { j.input.cartesianBasis = true; }),
		"Cartesian basis functions", bonding);
	for (const char * basis : {"6-31g*", "6-31G**"})
		add("bonding Cartesian basis", both(bonding, [basis](Job & j) { j.input.basis = basis; }),
			"Cartesian basis functions", both(bonding, [basis](Job & j) {
				j.input.basis = basis;
				j.geometry = {{1, 1}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.74}};
			}));
	add("spin-spin frequencies",
		both([](Job & j) { j.input.properties.spinSpinCoupling = true; }, Frequencies),
		"reports none from a frequency",
		both([](Job & j) { j.input.properties.nmrShielding = true; }, Frequencies));
	add("molden h transition metal",
		both(molden,
			 [](Job & j) {
				 j.geometry = Hydride(30);
				 j.input.basis = "cc-pvqz";
			 }),
		"cannot hold this basis", both(molden, [](Job & j) {
			j.geometry = Hydride(30);
			j.input.basis = "cc-pvtz";
		}));
	return rules;
}

void TestAnalysisRemarks() {
	const char * const reference = "describe the Hartree-Fock reference";
	Job job = Make(InputProgram::Metalquicha);
	Method(job, InputMethod::Ccsd);
	CHECK(Sentences(job, false).empty());
	job.input.properties.charges = true;
	CHECK(Has(Sentences(job, false), reference));
	Method(job, InputMethod::HartreeFock);
	CHECK(Sentences(job, false).empty());
	Method(job, InputMethod::RiMp2);
	CHECK(Has(Sentences(job, false), reference));
	job.input.properties.relaxedDensity = true;
	CHECK(Sentences(job, false).empty());
}

void RunRules(const std::vector<Rule> & rules) {
	for (const Rule & rule : rules) {
		Job refused = Make(rule.program);
		rule.refused(refused);
		const std::string got = Sentences(refused, true);
		if (!Has(got, rule.sentence)) {
			std::printf("FAIL  %s: expected a refusal with \"%s\", got:\n%s\n", rule.name,
						rule.sentence, got.c_str());
			failures++;
		}
		// Writing a refused input must not crash.
		CHECK(!WriteProgramInput(refused.input, refused.geometry, "x").empty());
		Job allowed = Make(rule.program);
		rule.allowed(allowed);
		const std::string blockers = Sentences(allowed, true);
		if (!blockers.empty()) {
			std::printf("FAIL  %s: the neighbour is refused:\n%s\n", rule.name, blockers.c_str());
			failures++;
		}
	}
}

void TestRemarksAndOffers() {
	Job job = Make(InputProgram::Terco);
	CHECK(Sentences(job, false).empty() && Sentences(job, true).empty());
	Dft(job, "mystery");
	CHECK(Has(Sentences(job, false), "program decides"));
	CHECK(Sentences(job, true).empty());
	Dft(job, "r2SCAN");
	CHECK(Sentences(job, false).empty());
	Task(job, InputTask::Optimize);
	CHECK(Has(Sentences(job, false), "DL-FIND"));
	Frequencies(job);
	CHECK(Has(Sentences(job, false), "symmetry number 1"));
	job.input.thermochemistry.symmetryNumber = 2;
	CHECK(Sentences(job, false).empty());

	job = Make(InputProgram::Metalquicha);
	Excite(job);
	CHECK(Sentences(job, false).empty());
	Open(job);
	CHECK(Has(Sentences(job, false), "no spin label"));

	for (InputProgram program : {InputProgram::Metalquicha, InputProgram::Terco}) {
		const bool mqc = program == InputProgram::Metalquicha;
		CHECK(Offers(program, InputTask::Frequencies));
		CHECK(Offers(program, InputTask::OptimizeAndFrequencies) == !mqc);
		CHECK(Offers(program, InputMethod::Ccsd) == mqc);
		CHECK(Offers(program, InputMethod::Mp2) == mqc);
		CHECK(Offers(program, InputMethod::Gfn1Xtb) == mqc);
		CHECK(Offers(program, InputMethod::RiCcsdT));
		CHECK(!OfferedBases(program).empty());
		CHECK(!OfferedCorrelationFittingBases(program).empty());
		CHECK(!OfferedScfFittingBases(program).empty());
		// Every offered functional is in the family table and terco accepts it.
		for (const std::string & functional : OfferedFunctionals(program)) {
			Job named = Make(program);
			Dft(named, functional.c_str());
			CHECK(Sentences(named, false).empty());
			CHECK(Sentences(named, true).empty());
		}
	}
}

// --- Text safety and numbers -----------------------------------------------

void TestEscaping() {
	Job job = Make(InputProgram::Terco);
	job.input.title = "a \"b\" \\ \xc3\xa9\n[x]\x7f\x01";
	Dft(job, "p\"b\\e\n\x7f");
	const std::string toml = Text(job);
	CHECK(Has(toml, "# a \"b\" \\ \xc3\xa9 [x]  \n[molecule]\n"));
	CHECK(Has(toml, "functional = \"p\\\"b\\\\e\\n\\u007F\"\n"));
	CHECK(Has(Text(job, 1), "3\na \"b\" \\ \xc3\xa9 [x]  \nO "));

	const std::vector<InputFile> files = WriteProgramInput(job.input, job.geometry, "a \"b\"");
	CHECK(files.size() == 2 && files[0].name == "a \"b\".toml" && files[1].name == "a \"b\".xyz");
	CHECK(Has(files[0].text, "geometry = \"a \\\"b\\\".xyz\"\n"));
	CHECK(Has(files[0].text, "json = \"a \\\"b\\\"_out.json\"\n"));

	job.input.program = InputProgram::Metalquicha;
	job.input.title = "q\"\\\nz \xff";
	const std::string json = Text(job);
	CHECK(Has(json, "\"title\": \"q\\\"\\\\\\nz \xef\xbf\xbd\""));
	CHECK(!json.empty() && json.back() == '\n');
}

struct CommaNumbers : std::numpunct<char> {
	char do_decimal_point() const override { return ','; }
	char do_thousands_sep() const override { return '.'; }
	std::string do_grouping() const override { return "\1"; }
};

void TestCommaLocale() {
	Job job = Make(InputProgram::Terco);
	job.input.scf.energyTolerance = 2.5e-9;
	Solvate(job);
	const std::string toml = Text(job), xyz = Text(job, 1);
	Job mqc = Make(InputProgram::Metalquicha);
	const std::string json = Text(mqc);

	const std::locale before = std::locale::global(std::locale(std::locale(), new CommaNumbers));
	bool system = false;
	for (const char * name : {"de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "German"})
		if (std::setlocale(LC_NUMERIC, name)) {
			system = true;
			break;
		}
	if (!system) std::printf("note: no comma C locale here; only the C++ locale is changed\n");
	Same(Text(job), toml, __LINE__);
	Same(Text(job, 1), xyz, __LINE__);
	Same(Text(mqc), json, __LINE__);

	Frame frame(nullptr);
	frame.AddAtom(1, CPoint3D(0.757f, -12.5f, 1234.5f));
	const InputGeometry geometry = InputGeometryOf(frame);
	CHECK(geometry.coordinates == (std::vector<double>{0.757, -12.5, 1234.5}));
	std::setlocale(LC_NUMERIC, "C");
	std::locale::global(before);
}

void TestGeometryOfFrame() {
	Frame frame(nullptr);
	frame.AddAtom(8, CPoint3D(0.0f, 0.0f, 0.1173f));
	frame.AddAtom(1, CPoint3D(1.0f, 0.0f, 0.0f));
	frame.AddAtom(1, CPoint3D(0.0f, 0.757f, -0.4692f));
	frame.AddAtom(1, CPoint3D(2.0f, 0.0f, 0.0f));
	frame.GetAtom(1).IsEffectiveFragment(true);
	frame.GetAtom(3).IsSIMOMMAtom(true);
	const InputGeometry geometry = InputGeometryOf(frame);
	CHECK(geometry.elements == (std::vector<int>{8, 1}));
	CHECK(geometry.coordinates == (std::vector<double>{0.0, 0.0, 0.1173, 0.0, 0.757, -0.4692}));
	CHECK(geometry.fragments.Empty());

	// Fragments are renumbered to the atoms that are left.
	Fragmentation fragments;
	fragments.fragments = {{{0, 1}, 0, 1}, {{2}, 1, 1}, {{3}, 0, 1}};
	fragments.listedBonds = {{0, 2}};
	CHECK(frame.SetFragmentation(fragments));
	Fragmentation left;
	left.fragments = {{{0}, 0, 1}, {{1}, 1, 1}};
	left.listedBonds = {{0, 1}};
	CHECK(InputGeometryOf(frame).fragments == left);
}

// --- Fragments ---------------------------------------------------------------

/// Two waters, each a fragment.
void TwoWaters(Job & j) {
	j.geometry = {{8, 1, 1, 8, 1, 1},
				  {0.0, 0.0, 0.1173, 0.0, 0.757, -0.4692, 0.0, -0.757, -0.4692, 0.0, 0.0, 3.1173,
				   0.0, 0.757, 2.5308, 0.0, -0.757, 2.5308}};
	j.geometry.fragments.fragments = {{{0, 1, 2}, 0, 1}, {{3, 4, 5}, 0, 1}};
	j.geometry.fragments.hydrogenCaps = true;
	j.input.fragments.enabled = true;
}

/// Ethane cut in the middle.
void Ethane(Job & j) {
	j.geometry = {{6, 1, 1, 1, 6, 1, 1, 1},
				  {0.0, 0.0, 0.0, -0.4, 1.0, 0.0, -0.4, -0.5, 0.9, -0.4, -0.5, -0.9,
				   1.5, 0.0, 0.0, 1.9,  1.0, 0.0, 1.9,  -0.5, 0.9, 1.9,  -0.5, -0.9}};
	j.geometry.fragments.fragments = {{{0, 1, 2, 3}, 0, 1}, {{4, 5, 6, 7}, 0, 1}};
	j.geometry.fragments.listedBonds = {{0, 4}};
	j.geometry.fragments.hydrogenCaps = true;
	j.input.fragments.enabled = true;
}

void Fmo(Job & j) { j.input.fragments.expansion = FragmentExpansion::Fmo; }
void FrozenEthane(Job & j) {
	Ethane(j);
	j.geometry.fragments.hydrogenCaps = false;
	Fmo(j);
}

/// Propane as two ethane-like fragments that share the middle carbon.
void Overlapping(Job & j) {
	j.geometry = {{6, 1, 1, 1, 6, 1, 1, 6, 1, 1, 1}, std::vector<double>(33, 0.0)};
	for (std::size_t i = 0; i < 11; i++) j.geometry.coordinates[3 * i] = static_cast<double>(i);
	j.geometry.fragments.fragments = {{{0, 1, 2, 3, 4, 5, 6}, 0, 1},
									  {{4, 5, 6, 7, 8, 9, 10}, 0, 1}};
	j.geometry.fragments.listedBonds = {{0, 4}, {4, 7}};
	j.geometry.fragments.hydrogenCaps = true;
	j.input.fragments.enabled = true;
}

Change With(const Change & first, const Change & second) {
	return [first, second](Job & j) {
		first(j);
		second(j);
	};
}

void TestFragmentText() {
	const auto text = [](const Change & change) {
		Job job = Make(InputProgram::Metalquicha);
		change(job);
		CHECK(Sentences(job, true).empty());
		return Packed(Text(job));
	};
	std::string got = text(TwoWaters);
	CHECK(Has(got, R"("molecular_multiplicity":1,"fragments":[[0,1,2],[3,4,5]],)"
				   R"("fragment_charges":[0,0],"fragment_multiplicities":[1,1]}])"));
	CHECK(Has(got, R"("keywords":{"fragmentation":{"method":"mbe","level":2}})"));
	CHECK(!Has(got, "connectivity"));

	got = text(With(TwoWaters, Fmo));
	CHECK(Has(got, R"("fragmentation":{"method":"fmo","level":2})"));

	got = text(Ethane);
	CHECK(Has(got, R"("connectivity":[[0,4,1]],"fragments":[[0,1,2,3],[4,5,6,7]])"));
	CHECK(Has(got, R"("fragmentation":{"method":"mbe","bond_breaking":"caps","level":2})"));

	got = text(FrozenEthane);
	CHECK(Has(got, R"("fragmentation":{"method":"fmo","bond_breaking":"afo","level":2})"));

	// A deck for frozen orbitals need not say what it cuts.
	got = text(With(FrozenEthane, [](Job & j) { j.geometry.fragments.listedBonds.clear(); }));
	CHECK(Has(got, R"("bond_breaking":"afo")") && !Has(got, "connectivity"));

	got = text(With(Overlapping, [](Job & j) { j.input.fragments.level = 1; }));
	CHECK(Has(got, R"("fragmentation":{"method":"gmbe","bond_breaking":"caps","level":1})"));

	// Not asked for, or not the program's.
	got = text(With(Ethane, [](Job & j) { j.input.fragments.enabled = false; }));
	CHECK(!Has(got, "fragment") && !Has(got, "connectivity"));
	Job terco = Make(InputProgram::Terco);
	Ethane(terco);
	CHECK(Sentences(terco, true).empty());
	CHECK(!Has(Text(terco), "fragment"));
	Job none = Make(InputProgram::Metalquicha);
	none.input.fragments.enabled = true;
	Same(Text(none), kMqcPlain, __LINE__);

	Job solvated = Make(InputProgram::Metalquicha);
	TwoWaters(solvated);
	Solvate(solvated);
	CHECK(Has(Sentences(solvated, false), "cavity of its own"));
}

std::vector<Rule> FragmentRules() {
	const InputProgram p = InputProgram::Metalquicha;
	const auto rule = [](const char * name, const Change & base, const Change & change,
						 const char * sentence, const Change & allowed) {
		return Rule{name, p, With(base, change), sentence, allowed};
	};
	const auto fragments = [](Job & j) -> std::vector<Fragment> & {
		return j.geometry.fragments.fragments;
	};
	const Change fmoWaters = With(TwoWaters, Fmo);
	std::vector<Rule> rules = {
		rule(
			"index out of range", TwoWaters, [=](Job & j) { fragments(j)[1].atoms.back() = 6; },
			"do not fit the atoms", TwoWaters),
		rule(
			"atom left out", TwoWaters, [=](Job & j) { fragments(j)[1].atoms.pop_back(); },
			"Atom 6 is in no fragment", TwoWaters),
		rule(
			"fragment parity", TwoWaters, [=](Job & j) { fragments(j)[1].charge = 1; },
			"Fragment 2 cannot have charge 1", TwoWaters),
		rule(
			"cap not listed", Ethane, [](Job & j) { j.geometry.fragments.listedBonds.clear(); },
			"Fragment 1 cannot have charge 0", Ethane),
		rule(
			"charge sum", TwoWaters,
			[=](Job & j) {
				fragments(j)[0].charge = 1;
				fragments(j)[1].charge = 1;
				fragments(j)[0].multiplicity = fragments(j)[1].multiplicity = 2;
				j.input.multiplicity = 3;
			},
			"add up to 2, not to the charge 0",
			With(TwoWaters,
				 [=](Job & j) {
					 fragments(j)[0].charge = 1;
					 fragments(j)[1].charge = -1;
					 fragments(j)[0].multiplicity = fragments(j)[1].multiplicity = 2;
					 j.input.multiplicity = 3;
				 })),
		rule("multiplicity sum", TwoWaters, Open, "add up to multiplicity 1",
			 With(TwoWaters,
				  [=](Job & j) {
					  fragments(j)[0].multiplicity = 3;
					  Open(j);
				  })),
		rule(
			"level 0", TwoWaters, [](Job & j) { j.input.fragments.level = 0; }, "between 1 and 10",
			With(TwoWaters, [](Job & j) { j.input.fragments.level = 10; })),
		rule(
			"cuts not known", Ethane,
			[](Job & j) {
				j.geometry.fragments.listedBonds.clear();
				j.geometry.fragments.hydrogenCaps = false;
			},
			"which bonds they cut", Ethane),
		rule("FMO overlap", Overlapping, Fmo, "share no atoms", Overlapping),
		rule(
			"FMO one fragment", fmoWaters,
			[=](Job & j) { fragments(j) = {{{0, 1, 2, 3, 4, 5}, 0, 1}}; }, "at least two fragments",
			fmoWaters),
		rule("FMO caps", Ethane, Fmo, "cut for hydrogen caps", FrozenEthane),
		rule(
			"FMO GFN2", fmoWaters, [](Job & j) { Method(j, InputMethod::Gfn2Xtb); }, "FMO runs",
			With(TwoWaters, [](Job & j) { Method(j, InputMethod::Gfn2Xtb); })),
		rule(
			"FMO double hybrid", fmoWaters, [](Job & j) { Dft(j, "b2plyp"); }, "FMO runs",
			With(fmoWaters, [](Job & j) { Dft(j, "pbe"); })),
		rule(
			"FMO MP2 cuts", FrozenEthane, [](Job & j) { Method(j, InputMethod::RiMp2); },
			"Hartree-Fock or DFT only",
			With(fmoWaters, [](Job & j) { Method(j, InputMethod::RiMp2); })),
		rule("FMO gradient", fmoWaters, Gradient, "energies only", With(TwoWaters, Gradient)),
		rule(
			"FMO open shell", fmoWaters,
			[=](Job & j) {
				fragments(j)[0].multiplicity = 3;
				Open(j);
			},
			"closed-shell fragments", fmoWaters),
		rule("FMO solvation", fmoWaters, Solvate, "Turn solvation off", With(TwoWaters, Solvate)),
		rule(
			"NMR frequencies", TwoWaters,
			[](Job & j) {
				j.input.properties.nmrShielding = true;
				Frequencies(j);
			},
			"NMR shielding of fragments",
			With(TwoWaters, [](Job & j) { j.input.properties.nmrShielding = true; })),
		rule("excited states", TwoWaters, Excite, "Excited states: metalquicha reports none",
			 With(TwoWaters,
				  [](Job & j) {
					  Excite(j);
					  j.input.fragments.enabled = false;
				  })),
	};
	using Properties = ProgramInput::Properties;
	const auto ask = [](bool Properties::*property) {
		return Change([property](Job & j) { j.input.properties.*property = true; });
	};
	// Never with fragments; allowed without them.
	const std::pair<bool Properties::*, const char *> whole[] = {
		{&Properties::spinSpinCoupling, "Spin-spin coupling: metalquicha reports none"},
		{&Properties::polarizability, "Polarizability: metalquicha reports none"},
		{&Properties::fukui, "Fukui indices: metalquicha reports none"},
		{&Properties::charges, "Atomic charges: metalquicha reports none"},
		{&Properties::naturalOrbitals, "Natural orbitals: metalquicha reports none"},
		{&Properties::intrinsicOrbitals, "Intrinsic orbitals: metalquicha reports none"}};
	for (const auto & [property, sentence] : whole)
		rules.push_back(rule(sentence, TwoWaters, ask(property), sentence, ask(property)));
	for (bool Properties::*file : {&Properties::bondingMolden, &Properties::bondingCube})
		rules.push_back(rule("orbital files", TwoWaters,
							 With(ask(&Properties::bondingAnalysis), ask(file)), "Orbital files",
							 With(TwoWaters, ask(&Properties::bondingAnalysis))));
	rules.push_back(rule("energy decomposition", TwoWaters,
						 With(ask(&Properties::bondingAnalysis), ask(&Properties::bondingEnergy)),
						 "Energy decomposition: metalquicha",
						 With(TwoWaters, ask(&Properties::bondingAnalysis))));
	// Only from the expansion over fragments that share no atoms.
	const std::pair<bool Properties::*, const char *> expanded[] = {
		{&Properties::bondOrders, "Bond orders: only from"},
		{&Properties::bondingAnalysis, "Bonding analysis: only from"},
		{&Properties::raman, "Raman: only from"}};
	for (const auto & [property, sentence] : expanded) {
		const Change asked =
			property == &Properties::raman ? With(ask(property), Frequencies) : ask(property);
		for (const Change & base : {Change(fmoWaters), Change(Overlapping)})
			rules.push_back(rule(sentence, base, asked, sentence, With(TwoWaters, asked)));
	}
	rules.push_back(rule("NMR FMO", fmoWaters, ask(&Properties::nmrShielding),
						 "NMR shielding of fragments",
						 With(Overlapping, ask(&Properties::nmrShielding))));
	return rules;
}

/// The heavy atoms' core potentials do not reach the fragments of FMO.
void TestFragmentEcp() {
	Job job = Make(InputProgram::Metalquicha);
	job.geometry = {{53, 1, 53, 1}, {0, 0, 0, 0, 0, 1.6, 0, 0, 5, 0, 0, 6.6}};
	job.geometry.fragments.fragments = {{{0, 1}, 0, 1}, {{2, 3}, 0, 1}};
	job.geometry.fragments.hydrogenCaps = true;
	job.input.fragments.enabled = true;
	CHECK(Sentences(job, true).empty());
	Fmo(job);
	CHECK(Has(Sentences(job, true), "FMO does not work with an effective core potential"));
}

// --- Read back -----------------------------------------------------------------

void TestRoundTrip() {
	const fs::path scratch =
		fs::temp_directory_path() /
		("mmp_program_input_" + std::to_string(static_cast<unsigned long>(MMP_GETPID())));
	fs::create_directories(scratch);
	for (InputProgram program : {InputProgram::Metalquicha, InputProgram::Terco}) {
		Job job = Make(program);
		job.input.title = "round \"trip\"";
		job.input.charge = 1;
		job.input.multiplicity = 2;
		job.geometry.coordinates[0] = -0.123456;
		if (program == InputProgram::Metalquicha) {
			// OH+ beside H: a cation and a doublet, whose spins add up.
			job.geometry.fragments.fragments = {{{0, 1}, 1, 1}, {{2}, 0, 2}};
			job.geometry.fragments.hydrogenCaps = true;
			job.input.fragments.enabled = true;
		}
		const std::vector<InputFile> files = WriteProgramInput(job.input, job.geometry, "trip");
		for (const InputFile & file : files)
			std::ofstream(scratch / file.name, std::ios::binary) << file.text;

		MoleculeData data{NULL};
		Progress progress;
		FileReader reader{&data, gPreferences, &progress};
		const bool read =
			!files.empty() && reader.ReadFile((scratch / files.front().name).string()) > 0;
		CHECK(read);
		if (!read) continue;
		const InputGeometry back = InputGeometryOf(*data.GetCurrentFramePtr());
		CHECK(back.elements == job.geometry.elements);
		CHECK(back.fragments == job.geometry.fragments);
		CHECK(back.coordinates.size() == job.geometry.coordinates.size());
		for (std::size_t i = 0; i < back.coordinates.size() && i < job.geometry.coordinates.size();
			 i++)
			CHECK(std::fabs(back.coordinates[i] - job.geometry.coordinates[i]) < 1e-6);
		CHECK(data.GetInputData()->Control->GetCharge() == 1);
		CHECK(data.GetInputData()->Control->GetMultiplicity() == 2);
	}
	std::error_code ignored;
	fs::remove_all(scratch, ignored);
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "core_program_input_test: unable to load preferences\n");
		return 2;
	}
	TestExactText();
	TestEcpText();
	TestElementRemarks();
	TestAngularMomentumRemarks();
	TestFittedCorrelation();
	TestPolarizabilityFunctions();
	TestOptimizerText();
	TestOptimizerRules();
	TestHessianMethod();
	RunRules(HeavyElementRules());
	TestAbsent();
	RunRules(CommonRules(InputProgram::Metalquicha));
	RunRules(CommonRules(InputProgram::Terco));
	RunRules(MqcRules());
	RunRules(TercoRules());
	TestRemarksAndOffers();
	TestAnalysisText();
	RunRules(AnalysisRules());
	TestAnalysisRemarks();
	TestEscaping();
	TestCommaLocale();
	TestGeometryOfFrame();
	TestFragmentText();
	RunRules(FragmentRules());
	TestFragmentEcp();
	TestRoundTrip();
	std::printf("%d failures\n", failures);
	return failures ? 1 : 0;
}
