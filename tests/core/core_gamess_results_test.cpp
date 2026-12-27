/*
 * Reads the JSON results file of GAMESS. The files are small ones this test
 * writes, with values chosen to show where each of them ends up.
 *
 * Usage: core_gamess_results_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "FileReader.h"
#include "BasisSet.h"
#include "Frame.h"
#include "Gradient.h"
#include "InputData.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#ifdef _WIN32
#include <process.h>
#define MMP_GETPID _getpid
#else
#include <unistd.h>
#define MMP_GETPID getpid
#endif

namespace fs = std::filesystem;

namespace {

int failures = 0;
fs::path scratch;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

bool Near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

std::string Write(const std::string & name, const std::string & content) {
	const fs::path path = scratch / name;
	std::ofstream out(path, std::ios::binary);
	out << content;
	return path.string();
}

std::string Replaced(std::string text, const std::string & what, const std::string & with) {
	const std::size_t at = text.find(what);
	CHECK(at != std::string::npos);
	if (at != std::string::npos) text.replace(at, what.size(), with);
	return text;
}

struct Loaded {
	MoleculeData data{NULL};
	Progress progress;
	FileReader reader{&data, gPreferences, &progress};
	long result = 0;

	explicit Loaded(const std::string & content, const std::string & name = "run.results.json") {
		result = reader.ReadFile(Write(name, content));
		if (result <= 0) std::printf("      refused: \"%s\"\n", Message().c_str());
	}
	std::string Message() const { return reader.AbortMessage() ? reader.AbortMessage() : ""; }
	bool Refused(const std::string & text) const {
		return result == 0 && Message().find(text) != std::string::npos;
	}
	const OrbitalRec & Orbitals(long frame, std::size_t set) {
		return *data.GetFrame(frame)->GetOrbitalSetVector().at(set);
	}
};

const std::string kFormat = R"("format": {"name": "gamess-results", "version": 1},
	"units": {"energy": "hartree", "length": "bohr"},)";

/// Two points of LiH, the second with orbitals; d shell on Li, sp and s listed before it.
/// The function order is not the one of the core.
const std::string kLithiumHydride = "{" + kFormat + R"(
	"later_key": [1, 2],
	"run": {"title": "lithium hydride", "type": "OPTIMIZE", "scf_type": "RHF",
		"dft_type": "NONE", "ci_type": "NONE", "cc_type": "NONE", "mp_level": 2},
	"status": "completed",
	"molecule": {"charge": 0, "multiplicity": 1, "atoms": [
		{"label": "LI", "atomic_number": 3, "nuclear_charge": 1.0},
		{"label": "H", "atomic_number": 1, "nuclear_charge": 1.0}]},
	"points": [
		{"number": 1, "coordinates": [[0, 0, 0], [0, 0, 3.0]], "energy": -7.5,
			"internal_gradient": {"maximum": 0.75, "rms": 0.25}},
		{"number": 4, "coordinates": [[0, 0, 0], [0, 0, 2.0]], "energy": -8.25,
			"scf": {"method": "RHF", "energy": -8.0}, "method_energies": {"mp2": -8.25},
			"gradient": {"maximum": 0.5, "rms": 0.3, "values": [[0, 0, 0.5], [0, 0, -0.5]]}}],
	"displaced_points": [{"number": 2, "coordinates": [[0, 0, 0], [0, 0, 3.1]], "energy": -7}],
	"basis": {"function_type": "cartesian",
		"function_order": {"s": ["s"], "p": ["z", "x", "y"],
			"d": ["zz", "yz", "yy", "zx", "yx", "xx"]},
		"shells": [
			{"atom": 2, "type": "s", "exponents": [1.0], "coefficients": [1.0]},
			{"atom": 1, "type": "sp", "exponents": [2.0, 0.5], "coefficients": [0.25, 0.75],
				"p_coefficients": [0.4, 0.6]},
			{"atom": 1, "type": "d", "exponents": [0.8], "coefficients": [1.0]}]},
	"orbitals": [{"kind": "canonical", "point": 1, "alpha": {
		"energies": [-0.5, 0.25], "occupations": [2, 0], "symmetries": ["A1", "B2"],
		"coefficients": [[100, 1, 13, 11, 12, 33, 23, 22, 31, 21, 11.5],
						 [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]]}}]
})";

void TestPoints() {
	Loaded run(kLithiumHydride);
	CHECK(run.result > 0);
	if (run.result <= 0) return;
	CHECK(run.data.GetNumFrames() == 2);
	const Frame & first = *run.data.GetFrame(0);
	const Frame & last = *run.data.GetFrame(1);
	CHECK(first.GetNumAtoms() == 2 && first.GetAtomType(0) == 3 && first.GetAtomType(1) == 1);
	CHECK(Near(first.GetAtom(1).Position.z, 3.0 * kBohr2AngConversion, 1.0e-6));
	CHECK(first.GetEnergy() == -7.5 && !first.GradientVectorAvailable());
	CHECK(last.GetEnergy() == -8.25);
	CHECK(last.GetEnergy(TypeOfEnergy::RHFEnergy) == -8.0);
	CHECK(last.GetMP2Energy() == -8.25);
	CHECK(first.GetMaxGradient() == 0.75f && first.GetRMSGradient() == 0.25f);
	CHECK(last.GetMaxGradient() == 0.5f && last.GetRMSGradient() == 0.3f);
	CPoint3D gradient;
	CHECK(last.RetrieveAtomGradient(1, gradient) && gradient.z == -0.5f);

	InputData & input = *run.data.GetInputData();
	CHECK(std::string(input.Data->GetTitle()) == "lithium hydride");
	CHECK(input.Control->GetRunType() == TypeOfRun::OptimizeRun);
	CHECK(input.Control->GetSCFType() == GAMESS_SCFType::GAMESS_RHF);
	CHECK(input.Control->GetMPLevel() == 2);
	CHECK(!input.Control->UseDFT());
}

void TestBasisAndOrbitals() {
	Loaded run(kLithiumHydride);
	if (run.result <= 0) return;
	const BasisSet * basis = run.data.GetBasisSet();
	CHECK(basis != nullptr);
	if (!basis) return;
	// The shells of Li come first, although the file starts with that of H.
	CHECK(basis->GetNumShells() == 3 && basis->GetNumBasisFuncs(false) == 11);
	CHECK(basis->Shells[0].ShellType == LShell && basis->Shells[1].ShellType == DShell &&
		  basis->Shells[2].ShellType == SShell);
	CHECK(basis->AtomShells(0).first == 0 && basis->AtomShells(0).last == 1);
	CHECK(basis->AtomShells(1).first == 2 && basis->AtomShells(1).last == 2);
	CHECK(basis->Shells[0].InputCoef == std::vector<float>({0.25f, 0.75f, 0.4f, 0.6f}));
	// (2/pi)^(3/4) for the exponent 1.
	CHECK(Near(basis->Shells[2].NormCoef[0], 0.71270547, 1.0e-6));
	// Li has a core potential: its element is still 3.
	CHECK(basis->GetNuclearChargeArray() == std::vector<long>({1, 1}));
	CHECK(basis->AreNuclearChargesValid());

	CHECK(run.data.GetFrame(1)->GetOrbitalSetVector().empty());
	CHECK(run.data.GetFrame(0)->GetOrbitalSetVector().size() == 1);
	const OrbitalRec & orbitals = run.Orbitals(0, 0);
	// s, then x y z, then xx yy zz xy xz yz, then the s of H.
	const std::vector<float> expected = {1, 11, 12, 13, 11.5, 22, 33, 21, 31, 23, 100};
	CHECK(std::vector<float>(orbitals.Vectors.begin(), orbitals.Vectors.begin() + 11) == expected);
	CHECK(orbitals.getNumAlphaOrbitals() == 2 && orbitals.getNumBetaOrbitals() == 0);
	CHECK(orbitals.getNumOccupiedAlphaOrbitals() == 1);
	CHECK(orbitals.getOrbitalWavefunctionType() == TypeOfWavefunction::RHF);
	CHECK(orbitals.getOrbitalType() == TypeOfOrbital::OptimizedOrbital);
	CHECK(orbitals.Energy == std::vector<float>({-0.5f, 0.25f}));
	CHECK(orbitals.SymType == std::vector<std::string>({"A1", "B2"}));
	CHECK(orbitals.TotalDensityPossible());
}

/// H2 with one s function on each atom and the given run type, orbital sets and more.
std::string Hydrogen(const std::string & scf, const std::string & orbitals,
					 const std::string & more = "") {
	return "{" + kFormat + R"("run": {"scf_type": ")" + scf + R"("},
		"molecule": {"charge": 0, "multiplicity": 1, "atoms": [
			{"atomic_number": 1, "nuclear_charge": 1}, {"atomic_number": 1, "nuclear_charge": 1}]},
		"points": [{"number": 1, "coordinates": [[0, 0, 0], [0, 0, 1.4]], "energy": -1.0)" +
		   more + R"(}],
		"basis": {"function_type": "cartesian", "shells": [
			{"atom": 1, "type": "s", "exponents": [1.0], "coefficients": [1.0]},
			{"atom": 2, "type": "s", "exponents": [1.0], "coefficients": [1.0]}]},
		"orbitals": )" +
		   orbitals + "}";
}

std::string Spin(const std::string & occupations) {
	return R"({"coefficients": [[1, 2], [3, 4]], "occupations": )" + occupations + "}";
}

void TestOccupations() {
	Loaded uhf(Hydrogen("UHF", R"([{"alpha": )" + Spin("[1, 1]") + R"(, "beta": )" +
								   Spin("[1, 0]") + "}]"));
	CHECK(uhf.result > 0);
	if (uhf.result > 0) {
		const OrbitalRec & set = uhf.Orbitals(0, 0);
		CHECK(set.getNumBetaOrbitals() == 2 && set.OrbOccupation.empty());
		CHECK(set.getNumOccupiedAlphaOrbitals() == 2 && set.getNumOccupiedBetaOrbitals() == 1);
		CHECK(set.VectorsB == std::vector<float>({1, 2, 3, 4}));
	}
	Loaded rohf(Hydrogen("ROHF", R"([{"alpha": )" + Spin("[2, 1]") + "}]"));
	CHECK(rohf.result > 0);
	if (rohf.result > 0) {
		CHECK(rohf.Orbitals(0, 0).getNumOccupiedAlphaOrbitals() == 2);
		CHECK(rohf.Orbitals(0, 0).getNumOccupiedBetaOrbitals() == 1);
	}
	// Two sets of one MCSCF: only the natural orbitals have occupations.
	Loaded mcscf(Hydrogen("MCSCF", R"([{"kind": "natural", "alpha": )" + Spin("[1.9, 0.1]") +
									   R"(}, {"kind": "mcscf", "alpha": )" + Spin("null") + "}]"));
	CHECK(mcscf.result > 0);
	if (mcscf.result > 0) {
		const OrbitalRec & natural = mcscf.Orbitals(0, 0);
		CHECK(natural.getOrbitalType() == TypeOfOrbital::NaturalOrbital);
		CHECK(natural.getOrbitalWavefunctionType() == TypeOfWavefunction::MCSCF);
		CHECK(natural.OrbOccupation == std::vector<float>({1.9f, 0.1f}));
		CHECK(natural.getNumOccupiedAlphaOrbitals() == 2);
		CHECK(!mcscf.Orbitals(0, 1).TotalDensityPossible());
	}
	// Localized orbitals have no occupations: a set of all electron pairs is full, a
	// partial one or one of a run with an open shell is not known to be.
	const std::string localized =
		Hydrogen("RHF", R"([{"kind": "localized", "alpha": )" + Spin("null") + "}]");
	const auto occupied = [&](const std::string & electrons) {
		Loaded run(Replaced(localized, "\"charge\": 0,", "\"charge\": 0, " + electrons));
		CHECK(run.result > 0);
		return run.result > 0 ? run.Orbitals(0, 0).getNumOccupiedAlphaOrbitals() : -1;
	};
	CHECK(occupied(R"("alpha_electrons": 2, "beta_electrons": 2,)") == 2);
	CHECK(occupied(R"("alpha_electrons": 3, "beta_electrons": 3,)") == 0);
	CHECK(occupied(R"("alpha_electrons": 2, "beta_electrons": 1,)") == 0);
	CHECK(occupied("") == 0);
	// Not filled from the bottom: the occupations themselves are kept.
	Loaded excited(Hydrogen("RHF", R"([{"alpha": )" + Spin("[0, 2]") + "}]"));
	CHECK(excited.result > 0);
	if (excited.result > 0) {
		CHECK(excited.Orbitals(0, 0).OrbOccupation == std::vector<float>({0, 2}));
		CHECK(excited.Orbitals(0, 0).getNumOccupiedAlphaOrbitals() == 2);
	}
}

void TestStates() {
	Loaded run(Hydrogen("RHF", "[]", R"(, "states": [
		{"number": 0, "energy": -1.0},
		{"number": 1, "excitation_energy": 0.5, "oscillator_strength": 0.25, "multiplicity": 1},
		{"number": 2, "excitation_energy": 0.6, "oscillator_strength": 0.0, "multiplicity": 3},
		{"number": 3, "excitation_energy": 0.7, "multiplicity": 1},
		{"number": 4, "excitation_energy": -0.1, "oscillator_strength": 0.5}])"));
	CHECK(run.result > 0);
	if (run.result <= 0) return;
	const auto & states = run.data.GetFrame(0)->GetSpectrumData().states;
	CHECK(states.size() == 2);
	if (states.size() != 2) return;
	CHECK(states[0].number == 1 && states[0].spin == "singlet" && states[1].spin == "triplet");
	CHECK(Near(states[0].energyEv, 13.605693, 1.0e-6) && states[0].oscillatorStrength == 0.25);
}

/// An H2 beside a water that is an effective fragment, with the two H as FMO fragments.
void TestFragments() {
	const std::string fragments = R"("effective_fragments": [
		{"name": "BARE", "atoms": [{"label": "X", "nuclear_charge": 0}]},
		{"name": "WATER", "atoms": [{"label": "O1", "nuclear_charge": 8}, {"nuclear_charge": 1},
			{"nuclear_charge": 1}]}],
		"fragments": [{"name": "a", "charge": 1, "atoms": [2]}, {"charge": 0, "atoms": [1]}],
		"atoms": [)";
	const std::string places = R"("gradient": {"maximum": 0.5, "rms": 0.25,
		"values": [[0, 0, 0.5], [0, 0, -0.5]]}, "effective_fragment_coordinates": [
		[9, 0, 0], [5, 0, 0], [5, 1.5, 1], [5, -1.5, 1]], "energy": -1.0)";
	const std::string file = Replaced(Replaced(Hydrogen("RHF", "[]"), "\"atoms\": [", fragments),
									  "\"energy\": -1.0", places);
	Loaded run(file);
	CHECK(run.result > 0);
	if (run.result <= 0) return;
	const Frame & frame = *run.data.GetFrame(0);
	CHECK(frame.GetNumAtoms() == 6);
	if (frame.GetNumAtoms() != 6) return;
	CHECK(!frame.GetAtom(1).IsEffectiveFragment());
	CHECK(frame.GetAtom(2).GetFragmentNumber() == 1 && frame.GetAtom(3).IsEffectiveFragment());
	CHECK(frame.GetAtom(3).GetFragmentNumber() == 2 && frame.GetAtomType(3) == 8);
	CHECK(Near(frame.GetAtom(3).Position.x, 5 * kBohr2AngConversion, 1.0e-6));
	CHECK(run.data.GetFragmentNames() == std::vector<std::string>({"BARE", "WATER"}));
	CHECK(run.data.GetBasisSet() && run.data.GetBasisSet()->GetNumShells() == 2);
	// The gradient does not cover the fragments, so only its size is kept.
	CHECK(!frame.GradientVectorAvailable() && frame.GetMaxGradient() == 0.5f);
	const auto & groups = frame.GetFrameFragmentation().fragments;
	CHECK(groups.size() == 2 && groups[0].atoms == std::vector<long>({1}) && groups[0].charge == 1);
	Loaded outside(Replaced(file, "\"atoms\": [2]", "\"atoms\": [3]"));
	CHECK(outside.result <= 0);
	Loaded incomplete(Replaced(file, "[9, 0, 0], ", ""));
	CHECK(incomplete.result <= 0);
}

void TestVibrations() {
	const std::string modes = R"("vibrations": {"frequencies": [-50.5, 4400.0],
		"symmetries": ["B1", "A1"], "reduced_masses": [1.0, 2.0], "ir_intensities": [0.5, 0.0],
		"normal_modes": [[[1, 0, 0], [0, 0, 0]], [[0, 0, 0.5], [0, 0, -0.5]]]}, "orbitals": )";
	const std::string file = Replaced(Hydrogen("RHF", "[]"), "\"orbitals\": ", modes);
	Loaded run(file);
	CHECK(run.result > 0);
	if (run.result > 0) {
		const VibRec * vibrations = run.data.GetFrame(0)->GetFrequencies();
		CHECK(vibrations != nullptr && vibrations->GetNumModes() == 2);
		if (!vibrations) return;
		CHECK(vibrations->Frequencies == std::vector<std::string>({"50.50i", "4400.00"}));
		CHECK(vibrations->Symmetry == std::vector<std::string>({"B1", "A1"}));
		CHECK(vibrations->Intensities == std::vector<float>({0.5f, 0.0f}));
		CHECK(vibrations->ReducedMass == std::vector<float>({1.0f, 2.0f}));
		// Displacements times the square root of the mass.
		const float weight = gPreferences->GetSqrtAtomMass(0);
		CHECK(Near(vibrations->GetModeVectors(0, 2)[0].x, weight, 1.0e-6));
		CHECK(Near(vibrations->GetModeVectors(1, 2)[1].z, -0.5 * weight, 1.0e-6));
	}
	CHECK(Loaded(Replaced(file, "[1.0, 2.0]", "[1.0]")).Refused("reduced_masses has 1 entries"));
	CHECK(Loaded(Replaced(file, "[[1, 0, 0], [0, 0, 0]]", "[[1, 0, 0]]")).Refused("Normal mode 1"));
}

/// What a run leaves out or could not compute does not keep the rest from being read.
void TestPartial() {
	const std::string bare = "{" + kFormat + R"("status": "failed", "run": {},
		"molecule": {"charge": 1, "multiplicity": 2, "atoms": [{"atomic_number": 2}],
			"coordinates": [[0, 0, 1]]},
		"points": [{"number": 1, "coordinates": [[0, 0, 0]], "energy": null, "gradient": null}]})";
	Loaded atom(bare);
	CHECK(atom.result > 0);
	if (atom.result > 0) {
		CHECK(atom.data.GetBasisSet() == nullptr);
		CHECK(!atom.data.GetFrame(0)->HasGradientData());
		CHECK(atom.data.GetInputData()->Control->GetCharge() == 1);
		CHECK(atom.data.GetInputData()->Control->GetMultiplicity() == 2);
	}
	// Without points, the starting geometry.
	Loaded started(Replaced(bare, "\"points\"", "\"later_points\""));
	CHECK(started.result > 0 && started.data.GetNumFrames() == 1);
	CHECK(Near(started.data.GetFrame(0)->GetAtom(0).Position.z, kBohr2AngConversion, 1.0e-6));
	// Orbitals are found by the number of their point, not by its place in the list.
	Loaded second(Replaced(kLithiumHydride, "\"point\": 1", "\"point\": 4"));
	CHECK(second.result > 0 && second.data.GetFrame(1)->GetOrbitalSetVector().size() == 1);
	Loaded displaced(Replaced(kLithiumHydride, "\"point\": 1", "\"point\": 2"));
	CHECK(displaced.result > 0 && displaced.data.GetFrame(1)->GetOrbitalSetVector().empty());
	Loaded spherical(Replaced(kLithiumHydride, "cartesian", "spherical"));
	CHECK(spherical.result > 0 && spherical.data.GetBasisSet() == nullptr);
	CHECK(spherical.data.GetFrame(0)->GetOrbitalSetVector().empty());
	// Any name will do: the content says what the file is.
	CHECK(Loaded(bare, "renamed.txt").result > 0);
}

void TestRefused() {
	struct Case {
		const char * what;
		const char * with;
		const char * message;
	};
	const Case cases[] = {
		{"\"version\": 1", "\"version\": 2", "version 2 of the GAMESS results format"},
		{"\"length\": \"bohr\"", "\"length\": \"angstrom\"", "length in angstrom"},
		{"\"atomic_number\": 3, ", "", "Atom 1 has no integer \"atomic_number\""},
		{"[[0, 0, 0], [0, 0, 3.0]]", "[[0, 0, 0]]", "Point 1: coordinates has 1 entries"},
		{"\"yx\", \"xx\"", "\"yx\", \"yx\"", "does not name every function once"},
		{"\"d\": [", "\"g\": [", "function_order of the d shells is missing"},
		{"{\"atom\": 2,", "{\"atom\": 3,", "Shell 1 is on an atom"},
		{"[100, 1, ", "[1, ", "coefficients row has 10 entries where 11"},
		{"\"number\": 4, ", "", "Point 2 has no integer \"number\""},
	};
	for (const Case & damaged : cases) {
		Loaded run(Replaced(kLithiumHydride, damaged.what, damaged.with));
		CHECK(run.Refused(damaged.message));
	}
	Loaded cut(kLithiumHydride.substr(0, kLithiumHydride.size() / 2));
	CHECK(cut.Refused("not valid JSON"));
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "core_gamess_results_test: unable to load preferences\n");
		return 2;
	}
	scratch = fs::temp_directory_path() /
			  ("mmp_gamess_results_" + std::to_string(static_cast<unsigned long>(MMP_GETPID())));
	fs::create_directories(scratch);

	TestPoints();
	TestBasisAndOrbitals();
	TestOccupations();
	TestStates();
	TestFragments();
	TestVibrations();
	TestPartial();
	TestRefused();

	std::error_code ec;
	fs::remove_all(scratch, ec);
	std::printf("%d failures\n", failures);
	return failures ? 1 : 0;
}
