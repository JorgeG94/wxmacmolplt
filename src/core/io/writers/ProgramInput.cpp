/*
 * What is common to the input writers: the tables of names, the checks that
 * hold for both programs, and the geometry taken from a frame.
 */

#include "ProgramInputDetail.h"

#include "Frame.h"
#include "Log.h"

#include "nlohmann/json.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <locale>
#include <sstream>

namespace mmp {

namespace input {

namespace {

const char * const kSymbols[] = {
	"H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",  "S",
	"Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
	"As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
	"In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd",
	"Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
	"Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm",
	"Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt"};
const int kElements = static_cast<int>(sizeof(kSymbols) / sizeof(kSymbols[0]));

enum : unsigned { kGga = 0, kDouble = 1, kMeta = 2, kRange = 4, kVv10 = 8 };

struct FamilyEntry {
	const char * name; ///< lowercase without '-' and '_'
	unsigned flags;
};

const FamilyEntry kFamilies[] = {
	{"b2plyp", kDouble},
	{"b2gpplyp", kDouble},
	{"mpw2plyp", kDouble},
	{"lda", kGga},
	{"lsda", kGga},
	{"slater", kGga},
	{"svwn", kGga},
	{"svwn5", kGga},
	{"svwnrpa", kGga},
	{"b3lyp", kGga},
	{"b3lyp5", kGga},
	{"b3pw91", kGga},
	{"revb3lyp", kGga},
	{"bhandh", kGga},
	{"bhandhlyp", kGga},
	{"bhhlyp", kGga},
	{"bh&hlyp", kGga},
	{"blyp", kGga},
	{"bp86", kGga},
	{"bp86vwn", kGga},
	{"hflyp", kGga},
	{"mpw1k", kGga},
	{"mpw91", kGga},
	{"o3lyp", kGga},
	{"olyp", kGga},
	{"opbe", kGga},
	{"pbe", kGga},
	{"pbe0", kGga},
	{"pbeh", kGga},
	{"revpbe", kGga},
	{"revpbe0", kGga},
	{"rpbe", kGga},
	{"pw91", kGga},
	{"pw86pbe", kGga},
	{"sogga11x", kGga},
	{"x3lyp", kGga},
	{"xlyp", kGga},
	{"bmk", kMeta},
	{"cf22d", kMeta},
	{"m05", kMeta},
	{"m052x", kMeta},
	{"m06", kMeta},
	{"m062x", kMeta},
	{"m06hf", kMeta},
	{"m06l", kMeta},
	{"m06sx", kMeta | kRange},
	{"m08hx", kMeta},
	{"m08so", kMeta},
	{"m11", kMeta | kRange},
	{"mbeef", kMeta},
	{"mn12l", kMeta},
	{"mn12sx", kMeta | kRange},
	{"mn15", kMeta},
	{"mn15l", kMeta},
	{"pkzb", kMeta},
	{"pw86b95", kMeta},
	{"scan", kMeta},
	{"rscan", kMeta},
	{"r2scan", kMeta},
	{"r2scan01", kMeta},
	{"scan0", kMeta},
	{"r2scan0", kMeta},
	{"r2scanh", kMeta},
	{"r2scan50", kMeta},
	{"revm06l", kMeta},
	{"revtpss", kMeta},
	{"revtpssh", kMeta},
	{"tpss", kMeta},
	{"tpss0", kMeta},
	{"tpssh", kMeta},
	{"wb97", kRange},
	{"wb97x", kRange},
	{"wb97xd", kRange},
	{"wb97xd3", kRange},
	{"camb3lyp", kRange},
	{"hse03", kRange},
	{"hse06", kRange},
	{"lcwpbe", kRange},
	{"lrcwpbe", kRange},
	{"lrcwpbeh", kRange},
	{"wb97xv", kRange | kVv10},
	{"wb97mv", kMeta | kRange | kVv10},
	{"b97mv", kMeta | kVv10},
};

/// The heaviest element of each basis set the programs ship.
struct Coverage {
	const char * name;
	int highest;
};

const Coverage kCoverage[] = {
	{"sto-3g", 54},      {"3-21g", 55},           {"6-31g", 36},
	{"6-31g*", 36},      {"6-31g**", 36},         {"6-31g(2df,p)", 18},
	{"6-31+g", 18},      {"6-31+g*", 18},         {"6-31+g**", 18},
	{"6-31++g", 18},     {"6-31++g*", 18},        {"6-31++g**", 18},
	{"6-311g", 53},      {"6-311g*", 53},         {"6-311g**", 53},
	{"6-311+g*", 20},    {"6-311+g**", 20},       {"6-311++g", 20},
	{"6-311++g**", 20},  {"6-311++g(2d,2p)", 20}, {"6-311++g(3df,3pd)", 18},
	{"cc-pvdz", 36},     {"cc-pvtz", 36},         {"cc-pvqz", 36},
	{"aug-cc-pvdz", 36}, {"aug-cc-pvtz", 36},     {"aug-cc-pvqz", 36},
	{"def2-mtzvp", 103}, {"def2-mtzvpp", 103},    {"def2-sv(p)", 86},
	{"def2-svp", 86},    {"def2-svpd", 86},       {"def2-tzvp", 86},
	{"def2-tzvpd", 86},  {"def2-tzvpp", 86},      {"def2-tzvppd", 86},
	{"def2-qzvp", 86},   {"def2-qzvpd", 86},      {"def2-qzvpp", 86},
	{"def2-qzvppd", 86}};

/// Elements beyond what the basis set or the solvation radii cover.
void CheckElements(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	const int heaviest = HeaviestElement(geometry);
	if (heaviest == 0) return;
	const std::string symbol = ElementSymbol(heaviest);
	const bool xtb = IsXtb(input.method);
	if (!xtb) {
		const std::string basis = Lowercase(input.basis);
		for (const Coverage & coverage : kCoverage)
			if (basis == coverage.name && heaviest > coverage.highest)
				issues.Remark("The basis may not cover " + symbol + ". Choose another basis set.");
	}
	// xTB's C-PCM has its own radii.
	const bool terco = input.program == InputProgram::Terco;
	if (input.solvation.model != InputSolvation::None && (terco || !xtb) &&
		heaviest > (terco ? 20 : 18))
		issues.Block(std::string(terco ? "terco" : "metalquicha") +
					 " has no solvation radius for " + symbol + ". Turn solvation off.");
}

bool Positive(double value) { return std::isfinite(value) && value > 0.0; }

/// Electrons of the neutral molecule; 0 when an element is unknown.
long long ProtonCount(const InputGeometry & geometry) {
	long long sum = 0;
	for (int element : geometry.elements) {
		if (!ElementSymbol(element)) return 0;
		sum += element;
	}
	return sum;
}

void CheckMolecule(const ProgramInput & input, const InputGeometry & geometry, Issues & issues) {
	if (geometry.elements.empty()) {
		issues.Block("The molecule has no atoms. Add atoms first.");
		return;
	}
	if (geometry.coordinates.size() != 3 * geometry.Atoms())
		issues.Block("The geometry does not have three coordinates for every atom.");
	if (!std::all_of(geometry.coordinates.begin(), geometry.coordinates.end(),
					 [](double value) { return std::isfinite(value); }))
		issues.Block("An atom has a coordinate that is not a number. Move or replace that atom.");
	for (std::size_t i = 0; i < geometry.Atoms(); i++)
		if (!ElementSymbol(geometry.elements[i]))
			issues.Block("Atom " + std::to_string(i + 1) + " (atomic number " +
						 std::to_string(geometry.elements[i]) +
						 ") is not a chemical element. Delete it or change its element.");

	if (input.multiplicity < 1) {
		issues.Block("The spin multiplicity must be 1 (singlet) or larger.");
		return;
	}
	const long long protons = ProtonCount(geometry);
	if (protons == 0) return;
	if (input.charge >= protons) {
		issues.Block("With this charge the molecule has no electrons. Lower the charge.");
		return;
	}
	// A charge below -protons is nonsense and would overflow the count.
	if (input.charge < -protons) {
		issues.Block(
			"The charge adds more electrons than the molecule can hold. Raise the charge.");
		return;
	}
	const long long electrons = protons - input.charge;
	const long long unpaired = input.multiplicity - 1;
	if (unpaired > electrons)
		issues.Block("The multiplicity asks for more unpaired electrons than the " +
					 std::to_string(electrons) + " the molecule has. Lower the multiplicity.");
	else if ((electrons - unpaired) % 2 != 0)
		issues.Block(std::to_string(electrons) + " electrons cannot have multiplicity " +
					 std::to_string(input.multiplicity) + ". Use an " +
					 (electrons % 2 ? "even" : "odd") +
					 " multiplicity, or change the charge by one.");
}

const char * Word(Minimizer minimizer) {
	switch (minimizer) {
		case Minimizer::Lbfgs:
			return "lbfgs";
		case Minimizer::ConjugateGradient:
			return "cg";
		case Minimizer::ConjugateGradientAuto:
			return "cg-auto";
		case Minimizer::SteepestDescent:
			return "sd";
		case Minimizer::NewtonRaphson:
			return "nr";
		case Minimizer::DampedDynamics:
			return "damped";
		case Minimizer::Stochastic:
			return "stochastic";
		case Minimizer::Genetic:
			return "genetic";
	}
	return "";
}

const char * Word(OptimizationCoordinates coordinates) {
	switch (coordinates) {
		case OptimizationCoordinates::Cartesian:
			return "cartesian";
		case OptimizationCoordinates::Hdlc:
			return "hdlc";
		case OptimizationCoordinates::HdlcTc:
			return "hdlc-tc";
		case OptimizationCoordinates::Dlc:
			return "dlc";
		case OptimizationCoordinates::DlcTc:
			return "dlc-tc";
	}
	return "";
}

/// Empty for ProgramDefault, which is not written.
const char * Word(HessianUpdate update) {
	switch (update) {
		case HessianUpdate::ProgramDefault:
			return "";
		case HessianUpdate::Bofill:
			return "bofill";
		case HessianUpdate::Powell:
			return "powell";
		case HessianUpdate::Bfgs:
			return "bfgs";
		case HessianUpdate::None:
			return "none";
	}
	return "";
}

const char * Word(LineSearch search) {
	switch (search) {
		case LineSearch::Automatic:
			return "auto";
		case LineSearch::EnergyTrust:
			return "energy-trust";
		case LineSearch::GradientTrust:
			return "gradient-trust";
		case LineSearch::Scaling:
			return "scaling";
	}
	return "";
}

void CheckOptimizer(const ProgramInput & input, Issues & issues) {
	const ProgramInput::Optimization & optimization = input.optimization;
	const std::string name = input.program == InputProgram::Terco ? "terco" : "metalquicha";
	if (optimization.maxSteps && *optimization.maxSteps < 1)
		issues.Block("The number of optimization steps must be at least 1.");
	if (optimization.gradientTolerance && !Positive(*optimization.gradientTolerance))
		issues.Block("The gradient tolerance of the optimization must be a positive number.");
	if (optimization.target == OptimizationTarget::Minimum &&
		!Offers(input.program, optimization.minimizer))
		issues.Block(name + " does not have this optimization algorithm. Choose L-BFGS.");
	if (HoldsHessian(optimization) && !Offers(input.program, optimization.hessianUpdate))
		issues.Block(name + " does not have this Hessian update. Choose Bofill.");
	if (optimization.coordinates == OptimizationCoordinates::Dlc)
		issues.Remark("DLC coordinates work only for a single connected molecule. Use HDLC for "
					  "several molecules.");
}

void CheckOptions(const ProgramInput & input, Issues & issues) {
	const bool xtb = IsXtb(input.method);
	const Functional functional = UsedFunctional(input);
	if (!xtb && input.basis.empty()) issues.Block("Choose a basis set.");
	if (input.method == InputMethod::Dft) {
		if (input.functional.empty())
			issues.Block("Choose a density functional.");
		else if (!functional.known)
			issues.Remark("The functional \"" + OneLine(input.functional) +
						  "\" is not in the list known here; the program decides whether it runs.");
	}

	// Which fits run: metalquicha has one auxiliary basis, terco one each, and
	// terco fits the MP2 part of a double hybrid.
	const bool terco = input.program == InputProgram::Terco;
	const bool correlationFit =
		IsRi(input.method) || (terco && (IsCorrelated(input.method) || functional.doubleHybrid));
	if (correlationFit && input.correlation.fittingBasis.empty())
		issues.Block("Choose an auxiliary basis for the RI approximation.");
	if (!xtb && input.scf.densityFitted && (terco || !IsRi(input.method)) &&
		input.scf.fittingBasis.empty())
		issues.Block("Choose a fitting basis for the density-fitted SCF.");

	if (input.scf.maxIterations && *input.scf.maxIterations < 1)
		issues.Block("The number of SCF iterations must be at least 1.");
	if (input.scf.energyTolerance && !Positive(*input.scf.energyTolerance))
		issues.Block("The SCF energy tolerance must be a positive number.");
	if (input.solvation.model != InputSolvation::None &&
		!(std::isfinite(input.solvation.dielectric) && input.solvation.dielectric >= 1.0))
		issues.Block("The dielectric constant must be at least 1.");
	if (Optimizes(input.task)) CheckOptimizer(input, issues);
	if (RunsFrequencies(input.task)) {
		if (!Positive(input.thermochemistry.temperature))
			issues.Block("The temperature must be above 0 K.");
		if (!Positive(input.thermochemistry.pressure))
			issues.Block("The pressure must be above 0.");
		if (input.thermochemistry.symmetryNumber < 1)
			issues.Block("The rotational symmetry number must be at least 1.");
	}
	if (input.excitedStates.enabled) {
		if (input.excitedStates.count < 1) issues.Block("Ask for at least one excited state.");
		// Only terco follows a state.
		if (terco && (input.task == InputTask::Gradient || Optimizes(input.task)) &&
			(input.excitedStates.target < 1 ||
			 input.excitedStates.target > input.excitedStates.count))
			issues.Block("The excited state to follow must be between 1 and the number of states.");
	}
}

} // namespace

Functional FamilyOf(const std::string & name) {
	std::string key;
	for (char c : name)
		if (c != '-' && c != '_')
			key += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
	Functional result;
	for (const FamilyEntry & entry : kFamilies) {
		if (key != entry.name) continue;
		result.known = true;
		result.doubleHybrid = (entry.flags & kDouble) != 0;
		result.metaGga = (entry.flags & kMeta) != 0;
		result.rangeSeparated = (entry.flags & kRange) != 0;
		result.vv10 = (entry.flags & kVv10) != 0;
	}
	return result;
}

bool IsXtb(InputMethod method) {
	return method == InputMethod::Gfn1Xtb || method == InputMethod::Gfn2Xtb;
}

bool IsRi(InputMethod method) {
	return method == InputMethod::RiMp2 || method == InputMethod::RiCcsd ||
		   method == InputMethod::RiCcsdT;
}

bool IsCoupledCluster(InputMethod method) {
	return method == InputMethod::Ccsd || method == InputMethod::RiCcsd ||
		   method == InputMethod::CcsdT || method == InputMethod::RiCcsdT;
}

bool IsCorrelated(InputMethod method) {
	return method == InputMethod::Mp2 || method == InputMethod::RiMp2 || IsCoupledCluster(method);
}

Functional UsedFunctional(const ProgramInput & input) {
	return input.method == InputMethod::Dft ? FamilyOf(input.functional) : Functional();
}

bool IsScfMethod(InputMethod method) {
	return method == InputMethod::HartreeFock || method == InputMethod::Dft;
}

bool Optimizes(InputTask task) {
	return task == InputTask::Optimize || task == InputTask::OptimizeAndFrequencies;
}

bool RunsFrequencies(InputTask task) {
	return task == InputTask::Frequencies || task == InputTask::OptimizeAndFrequencies;
}

std::vector<std::pair<const char *, const char *>>
OptimizerKeywords(InputProgram program, const ProgramInput::Optimization & optimization) {
	const ProgramInput::Optimization defaults;
	const bool terco = program == InputProgram::Terco;
	std::vector<std::pair<const char *, const char *>> keywords;
	if (optimization.target == OptimizationTarget::TransitionState) {
		keywords.emplace_back("target", "saddle");
		if (optimization.saddleMethod == SaddleMethod::Dimer)
			keywords.emplace_back("saddle_method", "dimer");
		else if (!terco) // which refuses its default algorithm here; terco refuses any
			keywords.emplace_back("algorithm", "prfo");
	} else if (optimization.minimizer != defaults.minimizer) {
		keywords.emplace_back("algorithm", Word(optimization.minimizer));
	}
	if (optimization.coordinates != defaults.coordinates)
		keywords.emplace_back("coordinates", Word(optimization.coordinates));
	if (HoldsHessian(optimization)) {
		if (terco && optimization.initialHessian == InitialHessian::DlFind)
			keywords.emplace_back("initial_hessian", "dlfind");
		if (optimization.hessianUpdate != defaults.hessianUpdate)
			keywords.emplace_back("hessian_update", Word(optimization.hessianUpdate));
	}
	if (terco && HasLineSearch(optimization) && optimization.lineSearch != defaults.lineSearch)
		keywords.emplace_back("line_search", Word(optimization.lineSearch));
	return keywords;
}

std::string Lowercase(std::string text) {
	for (char & c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
	return text;
}

int HeaviestElement(const InputGeometry & geometry) {
	int heaviest = 0;
	for (int element : geometry.elements)
		if (ElementSymbol(element) && element > heaviest) heaviest = element;
	return heaviest;
}

bool UsesEcp(const ProgramInput & input, const InputGeometry & geometry) {
	return !IsXtb(input.method) && Lowercase(input.basis).compare(0, 5, "def2-") == 0 &&
		   HeaviestElement(geometry) > 36;
}

const char * ElementSymbol(int number) {
	return number >= 1 && number <= kElements ? kSymbols[number - 1] : nullptr;
}

std::string OneLine(const std::string & text) {
	// A round trip through the JSON writer replaces bytes that are not UTF-8.
	const nlohmann::json value = text;
	std::string valid =
		nlohmann::json::parse(value.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace))
			.get<std::string>();
	for (char & c : valid)
		if (static_cast<unsigned char>(c) < 0x20 || c == 0x7f) c = ' ';
	return valid;
}

std::string FloatText(double value) {
	if (std::isnan(value)) return "nan";
	if (std::isinf(value)) return value > 0 ? "inf" : "-inf";
	// nlohmann writes the shortest form that reads back, whatever the locale.
	return nlohmann::json(value).dump();
}

} // namespace input

namespace {

/// The shortest decimal that reads back as value, as a double.
double AsWritten(float value) {
	for (int digits = std::numeric_limits<float>::digits10;
		 digits <= std::numeric_limits<float>::max_digits10; digits++) {
		std::ostringstream out;
		out.imbue(std::locale::classic());
		out.precision(digits);
		out << value;
		std::istringstream asFloat(out.str()), asDouble(out.str());
		asFloat.imbue(std::locale::classic());
		asDouble.imbue(std::locale::classic());
		float back = 0.0f;
		double result = 0.0;
		if (asFloat >> back && back == value && asDouble >> result) return result;
	}
	return static_cast<double>(value);
}

using Names = std::vector<std::string>;

} // namespace

InputGeometry InputGeometryOf(const Frame & frame) {
	InputGeometry geometry;
	for (const mpAtom & atom : frame.GetAtoms()) {
		if (atom.IsEffectiveFragment() || atom.IsSIMOMMAtom()) continue;
		geometry.elements.push_back(atom.GetType());
		geometry.coordinates.push_back(AsWritten(atom.Position.x));
		geometry.coordinates.push_back(AsWritten(atom.Position.y));
		geometry.coordinates.push_back(AsWritten(atom.Position.z));
	}
	const std::size_t left = frame.GetAtoms().size() - geometry.Atoms();
	geometry.fragments = frame.GetFrameFragmentation();
	if (left && !geometry.fragments.Empty())
		for (long i = frame.GetNumAtoms() - 1; i >= 0; i--) // from the end, so that i holds
			if (frame.GetAtom(i).IsEffectiveFragment() || frame.GetAtom(i).IsSIMOMMAtom())
				geometry.fragments.DeleteAtom(i);
	if (left) MMP_LOG_INFO("Input file: %zu fragment or MM atoms left out", left);
	return geometry;
}

bool RelaxedDensityApplies(const ProgramInput & input) {
	return input.program == InputProgram::Metalquicha && input.method == InputMethod::RiMp2 &&
		   (input.properties.charges || input.properties.bondOrders ||
			input.properties.bondingAnalysis);
}

bool HoldsHessian(const ProgramInput::Optimization & optimization) {
	return optimization.target == OptimizationTarget::TransitionState
			   ? optimization.saddleMethod == SaddleMethod::Prfo
			   : optimization.minimizer == Minimizer::NewtonRaphson;
}

bool HasLineSearch(const ProgramInput::Optimization & optimization) {
	return optimization.target == OptimizationTarget::Minimum &&
		   (optimization.minimizer == Minimizer::Lbfgs ||
			optimization.minimizer == Minimizer::ConjugateGradient ||
			optimization.minimizer == Minimizer::ConjugateGradientAuto ||
			optimization.minimizer == Minimizer::SteepestDescent);
}

bool Offers(InputProgram program, InputTask task) {
	return program == InputProgram::Terco || task != InputTask::OptimizeAndFrequencies;
}

bool Offers(InputProgram program, InputMethod method) {
	if (program == InputProgram::Metalquicha) return true;
	return method == InputMethod::HartreeFock || method == InputMethod::Dft ||
		   method == InputMethod::RiMp2 || method == InputMethod::RiCcsd ||
		   method == InputMethod::RiCcsdT;
}

bool Offers(InputProgram program, Minimizer minimizer) {
	return program == InputProgram::Terco ||
		   (minimizer != Minimizer::Stochastic && minimizer != Minimizer::Genetic);
}

bool Offers(InputProgram program, HessianUpdate update) {
	return program == InputProgram::Terco || update != HessianUpdate::Bfgs;
}

const Names & OfferedFunctionals(InputProgram program) {
	// metalquicha's own names (mqc_xc_spec.f90); it also takes libxc's.
	static const Names mqc = {"b3lyp",     "pbe0",      "pbe",     "wb97x-v",  "wb97m-v",
							  "wb97x",     "cam-b3lyp", "r2scan",  "b97m-v",   "blyp",
							  "bhandhlyp", "svwn",      "tpss",    "m06-l",    "scan",
							  "scan0",     "r2scan0",   "r2scanh", "r2scan50", "r2scan01",
							  "b2plyp",    "b2gp-plyp", "mpw2plyp"};
	// The whole functionals of terco's docs/functionals.md.
	static const Names terco = {
		"b3lyp",   "pbe0",      "pbe",      "wb97x-v", "wb97m-v",  "wb97x",    "r2scan",
		"blyp",    "bp86",      "tpss",     "tpssh",   "m062x",    "m06",      "m06l",
		"b2plyp",  "b2gp-plyp", "mpw2plyp", "svwn",    "svwn_rpa", "b3lyp5",   "b3pw91",
		"bhandh",  "bhandhlyp", "bp86vwn",  "hflyp",   "mpw1k",    "mpw91",    "o3lyp",
		"olyp",    "opbe",      "pw86pbe",  "pw91",    "revb3lyp", "revpbe",   "revpbe0",
		"rpbe",    "sogga11x",  "wb97",     "x3lyp",   "xlyp",     "bmk",      "cf22d",
		"m05",     "m052x",     "m06hf",    "m06sx",   "m08hx",    "m08so",    "m11",
		"mbeef",   "mn12l",     "mn12sx",   "mn15",    "mn15l",    "pkzb",     "pw86b95",
		"r2scan0", "r2scan50",  "r2scanh",  "revm06l", "revtpss",  "revtpssh", "rscan",
		"scan",    "scan0",     "tpss0"};
	return program == InputProgram::Terco ? terco : mqc;
}

const Names & OfferedBases(InputProgram program) {
	static const Names mqc = {"def2-svp",          "def2-tzvp",    "6-31g*",     "cc-pvdz",
							  "cc-pvtz",           "sto-3g",       "3-21g",      "6-31g",
							  "6-31g**",           "6-31g(2df,p)", "6-311g",     "6-311g*",
							  "6-311g**",          "6-311++g",     "6-311++g**", "6-311++g(2d,2p)",
							  "6-311++g(3df,3pd)", "def2-sv(p)",   "def2-svpd",  "def2-tzvpd",
							  "def2-tzvpp",        "def2-tzvppd",  "def2-qzvp",  "def2-qzvpd",
							  "def2-qzvpp",        "def2-qzvppd",  "def2-mtzvp", "def2-mtzvpp",
							  "cc-pvqz",           "aug-cc-pvdz",  "aug-cc-pvtz"};
	static const Names terco = {
		"def2-svp",     "def2-tzvp",   "6-31g*",     "cc-pvdz",         "cc-pvtz",
		"sto-3g",       "3-21g",       "6-31g",      "6-31g**",         "6-31+g",
		"6-31+g*",      "6-31+g**",    "6-31++g",    "6-31++g*",        "6-31++g**",
		"6-31g(2df,p)", "6-311g",      "6-311g*",    "6-311g**",        "6-311+g*",
		"6-311+g**",    "6-311++g",    "6-311++g**", "6-311++g(2d,2p)", "6-311++g(3df,3pd)",
		"def2-sv(p)",   "def2-svpd",   "def2-tzvpd", "def2-tzvpp",      "def2-tzvppd",
		"def2-qzvp",    "def2-qzvpd",  "def2-qzvpp", "def2-qzvppd",     "cc-pvqz",
		"aug-cc-pvdz",  "aug-cc-pvtz", "aug-cc-pvqz"};
	return program == InputProgram::Terco ? terco : mqc;
}

const Names & OfferedCorrelationFittingBases(InputProgram program) {
	static const Names mqc = {"cc-pvdz-rifit",     "cc-pvtz-rifit",     "def2-svp-rifit",
							  "def2-tzvp-rifit",   "def2-sv(p)-rifit",  "def2-svpd-rifit",
							  "def2-tzvpd-rifit",  "def2-tzvpp-rifit",  "def2-tzvppd-rifit",
							  "def2-qzvp-rifit",   "def2-qzvpp-rifit",  "def2-qzvppd-rifit",
							  "aug-cc-pvdz-rifit", "aug-cc-pvtz-rifit", "aug-cc-pvqz-rifit",
							  "aug-cc-pv5z-rifit", "aug-cc-pv6z-rifit"};
	static const Names terco = {"cc-pvdz-rifit",     "cc-pvtz-rifit",     "cc-pvqz-rifit",
								"def2-svp-rifit",    "def2-tzvp-rifit",   "def2-svpd-rifit",
								"def2-tzvpd-rifit",  "def2-tzvpp-rifit",  "def2-tzvppd-rifit",
								"def2-qzvpp-rifit",  "def2-qzvppd-rifit", "aug-cc-pvdz-rifit",
								"aug-cc-pvtz-rifit", "aug-cc-pvqz-rifit"};
	return program == InputProgram::Terco ? terco : mqc;
}

const Names & OfferedScfFittingBases(InputProgram program) {
	static const Names mqc = {"def2-universal-jkfit", "cc-pvtz-jkfit", "def2-sv(p)-jkfit"};
	static const Names terco = {"def2-universal-jkfit", "cc-pvtz-jkfit", "cc-pvqz-jkfit"};
	return program == InputProgram::Terco ? terco : mqc;
}

std::vector<InputIssue> CheckProgramInput(const ProgramInput & input,
										  const InputGeometry & geometry) {
	input::Issues issues;
	input::CheckMolecule(input, geometry, issues);
	input::CheckOptions(input, issues);
	input::CheckElements(input, geometry, issues);
	if (input.program == InputProgram::Terco)
		input::CheckTerco(input, geometry, issues);
	else
		input::CheckMqc(input, geometry, issues);
	return issues.Take();
}

std::vector<InputFile> WriteProgramInput(const ProgramInput & input, const InputGeometry & geometry,
										 const std::string & stem) {
	return input.program == InputProgram::Terco ? input::WriteTerco(input, geometry, stem)
												: input::WriteMqc(input, geometry, stem);
}

} // namespace mmp
