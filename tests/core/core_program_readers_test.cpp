/*
 * Reads the files of metalquicha and terco, and the trajectory xyz files both
 * write. The inputs are small files this test writes to a temporary directory.
 *
 * Real output of the programs is in tests/golden/inputs, which the tests also
 * copy and damage.
 *
 * Usage: core_program_readers_test <MacMolPlt.Prefs.xml> <tests/golden/inputs>
 */

#include "Globals.h"
#include "FileReader.h"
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
#include <iterator>
#include <string>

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
fs::path inputs; ///< tests/golden/inputs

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
	fs::create_directories(path.parent_path());
	std::ofstream out(path, std::ios::binary);
	out << content;
	return path.string();
}

std::string Input(const std::string & name) {
	std::ifstream in(inputs / name, std::ios::binary);
	const std::string content((std::istreambuf_iterator<char>(in)),
							  std::istreambuf_iterator<char>());
	CHECK(!content.empty());
	return content;
}

std::string Replaced(std::string text, const std::string & what, const std::string & with) {
	const std::size_t at = text.find(what);
	CHECK(at != std::string::npos);
	if (at != std::string::npos) text.replace(at, what.size(), with);
	return text;
}

/// One file read into fresh molecule data.
struct Loaded {
	MoleculeData data{NULL};
	Progress progress;
	FileReader reader{&data, gPreferences, &progress};
	long result = 0;

	explicit Loaded(const std::string & path) { result = reader.ReadFile(path); }
	/// Read as the type a person chose, as the app does after its dialog.
	Loaded(const std::string & path, TextFileType type) {
		std::FILE * file = std::fopen(path.c_str(), "rb");
		CHECK(file != NULL);
		if (!file) return;
		{
			BufferFile buffer(file, false);
			reader.SetSourcePath(path);
			result = reader.Read(&buffer, type);
		}
		std::fclose(file);
	}
	std::string Message() const { return reader.AbortMessage() ? reader.AbortMessage() : ""; }
	Frame & At(long index) {
		long last = data.GetNumFrames() - 1;
		if (index < last) last = index < 0 ? 0 : index;
		Frame * frame = data.GetFrame(last);
		return *frame;
	}
	/// Refused, with a message that holds text.
	bool Refused(const std::string & text) const {
		const bool refused = result == 0 && Message().find(text) != std::string::npos;
		if (!refused) std::printf("      got result %ld, \"%s\"\n", result, Message().c_str());
		return refused;
	}
	long Charge() { return data.GetInputData()->Control->GetCharge(); }
	long Multiplicity() { return data.GetInputData()->Control->GetMultiplicity(); }
};

void TestTrajectoryEnergies() {
	const std::string atom = "1\n";
	const std::string path =
		Write("energies.xyz", atom + "step 1  E =      -74.962005712279 Hartree\nH 0 0 0\n" + atom +
								  "step 2   E = -76.125\nH 0 0 0\n" + atom +
								  "image 1 of 3   E = -1.5\nH 0 0 0\n" + atom +
								  "Energy = -2.5\nH 0 0 0\n" + atom + "-3.5 E = 9\nH 0 0 0\n" +
								  atom + "TE = 4 BE=5 E 6\nH 0 0 0\n");
	Loaded xyz(path);
	CHECK(xyz.result > 0);
	CHECK(xyz.data.GetNumFrames() == 6);
	const double expected[6] = {-74.962005712279, -76.125, -1.5, -2.5, -3.5, 0.0};
	for (long i = 0; i < 6; i++) CHECK(Near(xyz.At(i).GetEnergy(), expected[i], 1e-9));
}

const std::string kWaterXyz = "3\nwater\nO 0 0 0.1\nH 0 0.77 -0.47\nH 0 -0.77 -0.47\n";

std::string Deck(const std::string & molecules, const std::string & driver = "Energy") {
	return "{\"schema\": {}, \"molecules\": [" + molecules +
		   "], \"model\": {\"method\": \"hf\"}, "
		   "\"driver\": \"" +
		   driver + "\"}";
}

long BondsOfOrder(Frame & frame, BondOrder order) {
	long count = 0;
	for (long i = 0; i < frame.GetNumBonds(); i++)
		if (frame.GetBondOrder(i) == order) count++;
	return count;
}

void TestMqcDeck() {
	Write("deck/water.xyz", kWaterXyz);
	// Only one of the two bonds of water is listed, and one bond that bonding
	// by distance does not find.
	Loaded deck(Write(
		"deck/deck.json",
		Deck("{\"xyz\": \"water.xyz\", \"molecular_charge\": -1, \"molecular_multiplicity\": 2, "
			 "\"connectivity\": [[1, 0, 2], [1, 2, 3]]},"
			 "{\"symbols\": [\"H\", \"H\"], \"geometry\": [0, 0, 0, 0, 0, 0.74]}")));
	CHECK(deck.result > 0);
	CHECK(deck.data.GetNumFrames() == 2);
	CHECK(deck.At(0).GetNumAtoms() == 3);
	CHECK(deck.At(0).GetNumBonds() == 3);
	CHECK(BondsOfOrder(deck.At(0), BondOrder::kSingleBond) == 1);
	CHECK(BondsOfOrder(deck.At(0), BondOrder::kDoubleBond) == 1);
	CHECK(BondsOfOrder(deck.At(0), BondOrder::kTripleBond) == 1);
	CHECK(deck.At(1).GetNumAtoms() == 2);
	CHECK(deck.Charge() == -1);
	CHECK(deck.Multiplicity() == 2);

	Loaded missing(Write("deck/missing.json", Deck("{\"xyz\": \"nowhere.xyz\"}")));
	CHECK(missing.Refused((scratch / "deck").string() + "/nowhere.xyz"));
	Loaded count(Write("deck/count.json",
					   Deck("{\"symbols\": [\"H\", \"H\"], \"geometry\": [0, 0, 0, 0, 0]}")));
	CHECK(count.Refused("5 entries where 6"));
	Loaded bond(
		Write("deck/bond.json", Deck("{\"xyz\": \"water.xyz\", \"connectivity\": [[0, 3, 1]]}")));
	CHECK(bond.Refused("[0, 3, 1]"));
	Loaded element(
		Write("deck/element.json", Deck("{\"symbols\": [\"Qq\"], \"geometry\": [0, 0, 0]}")));
	CHECK(element.Refused("Qq"));
	Loaded type(
		Write("deck/type.json", Deck("{\"xyz\": \"water.xyz\", \"molecular_charge\": \"one\"}")));
	CHECK(type.Refused("molecular_charge"));

	// A deck read from memory cannot find its xyz file.
	const std::string text = Deck("{\"xyz\": \"water.xyz\"}");
	std::FILE * file = std::fopen(Write("deck/buffer.json", text).c_str(), "rb");
	CHECK(file != NULL);
	if (file) {
		BufferFile buffer(file, false);
		MoleculeData data(NULL);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		CHECK(reader.Read(&buffer, kMqcInputType) == 0);
		CHECK(reader.Aborted());
		CHECK(std::string(reader.AbortMessage()).find("unknown") != std::string::npos);
		std::fclose(file);
	}
}

/// Copy a golden input into dir, so that a test can damage its neighbours.
void Copy(const std::string & name, const std::string & dir) {
	Write(dir + "/" + name, Input("metalquicha/" + name));
}

/// The water Hessian run with one change in its output.
std::string Hessian(const std::string & dir, const std::string & what, const std::string & with) {
	Copy("water.xyz", dir);
	Copy("water_hess.json", dir);
	return Write(dir + "/output_water_hess.json",
				 Replaced(Input("metalquicha/output_water_hess.json"), what, with));
}

void TestMqcVibrations() {
	Loaded water((inputs / "metalquicha/output_water_hess.json").string());
	CHECK(water.result > 0);
	CHECK(Near(water.At(0).GetEnergy(), -74.96200571227925, 1e-10));
	CHECK(Near(water.At(0).GetEnergy(TypeOfEnergy::RHFEnergy), -74.96200571227925, 1e-10));
	CHECK(Near(water.At(0).GetMaxGradient(), 0.067617, 1e-5));
	const VibRec * vibs = water.At(0).GetFrequencies();
	CHECK(vibs != NULL);
	if (vibs) {
		CHECK(vibs->Frequencies == (std::vector<std::string>{"1998.91", "4448.41", "4776.67"}));
		CHECK(vibs->NormMode.size() == 9);
		const double ir[3] = {12.629320299812308, 33.8611436471531, 16.5803385868668};
		const double mass[3] = {1.0836070636304254, 1.0446490821747274, 1.0848002474320393};
		for (std::size_t i = 0; i < 3; i++) {
			CHECK(Near(vibs->Intensities[i], ir[i] / 42.2561, 1e-5));
			CHECK(Near(vibs->ReducedMass[i], mass[i], 1e-5));
		}
	}

	// A list of the vibrations only, without the six rigid motions.
	const std::string all = Input("metalquicha/output_water_hess.json");
	const std::size_t from = all.find("\"vibrational_analysis\"");
	CHECK(from != std::string::npos);
	const std::size_t to = all.find('}', from);
	Loaded three(
		Hessian("three", all.substr(from, to - from + 1),
				"\"vibrational_analysis\": {\"frequencies_cm1\": [1998.9, 4448.4, 4776.7]}"));
	CHECK(three.result > 0 && three.At(0).GetNumberNormalModes() == 3);

	// Frequencies that cannot be paired with computed modes are left out.
	const char * const wrong[] = {"[1998.9, 4448.4]", "[1998.9, 4448.4, 4776.7, 5000]",
								  "[1500, 4448.4, 4776.7]", "[1998.9, 4448.4, \"NaN\"]"};
	for (const char * list : wrong) {
		Loaded refused(
			Hessian("wrong", all.substr(from, to - from + 1),
					std::string("\"vibrational_analysis\": {\"frequencies_cm1\": ") + list + "}"));
		CHECK(refused.result > 0);
		CHECK(refused.At(0).GetNumberNormalModes() == 0);
	}
	// One of the six smallest is not near zero: nothing may be thrown away.
	Loaded soft(Hessian("soft", "4.23128184694796863E-2", "-3.15E+1"));
	CHECK(soft.result > 0 && soft.At(0).GetNumberNormalModes() == 0);

	Loaded short_(Hessian("short", "\"n_modes\": 9", "\"n_modes\": 8"));
	CHECK(short_.Refused("n_modes is 8"));
}

/// H2 along z with a negative spring: one imaginary vibration.
void TestImaginaryFrequency() {
	const double spring = -0.1; // hartree/bohr^2
	const double wavenumber = std::sqrt(-spring / (gPreferences->GetAtomMass(0) / 2.0)) * 5140.4871;
	std::string hessian;
	for (int row = 0; row < 6; row++) {
		hessian += row ? ", [" : "[";
		for (int column = 0; column < 6; column++) {
			double value = 0.0;
			if (row % 3 == 2 && column % 3 == 2) value = row == column ? spring : -spring;
			hessian += (column ? ", " : "") + std::to_string(value);
		}
		hessian += "]";
	}
	Write("imaginary/h2.json",
		  Deck("{\"symbols\": [\"H\", \"H\"], \"geometry\": [0, 0, 0, 0, 0, 1.2]}"));
	Loaded h2(Write("imaginary/output_h2.json",
					"{\"h2\": {\"total_energy\": -1.0, \"hessian\": [" + hessian +
						"], \"vibrational_analysis\": {\"frequencies_cm1\": [" +
						std::to_string(-wavenumber) + "]}}}"));
	CHECK(h2.result > 0);
	const VibRec * vibs = h2.At(0).GetFrequencies();
	CHECK(vibs != NULL);
	if (vibs) {
		CHECK(vibs->Frequencies.size() == 1);
		char expected[32];
		std::snprintf(expected, sizeof(expected), "%.2fi", wavenumber);
		CHECK(vibs->Frequencies.front() == expected);
		CHECK(Near(std::fabs(vibs->NormMode[0].z), std::sqrt(0.5), 1e-5));
		CHECK(Near(vibs->NormMode[0].z, -vibs->NormMode[1].z, 1e-5));
	}
}

void TestMqcOutput() {
	// The atoms are in the deck.
	Loaded alone(
		Write("alone/output_water_hess.json", Input("metalquicha/output_water_hess.json")));
	CHECK(alone.Refused((scratch / "alone").string() + "/water_hess.json"));

	// An optimization belongs to the optimised geometry, never the deck's.
	Loaded optimised((inputs / "metalquicha/output_water_opt.json").string());
	CHECK(optimised.result > 0);
	CPoint3D oxygen;
	CHECK(optimised.At(0).GetAtomPosition(0, oxygen));
	CHECK(Near(oxygen.z, 0.145592, 1e-5));
	Copy("water.xyz", "noopt");
	Copy("water_opt.json", "noopt");
	const std::string output =
		Write("noopt/output_water_opt.json", Input("metalquicha/output_water_opt.json"));
	Loaded without(output);
	CHECK(without.Refused("output_water_opt_optimization.json"));
	const std::string record = Input("metalquicha/output_water_opt_optimization.json");
	Write("noopt/output_water_opt_optimization.json",
		  Replaced(record, "\"final_energy\": -0.749", "\"final_energy\": -0.739"));
	Loaded stale(output);
	CHECK(stale.Refused("different runs"));
	Write("noopt/output_water_opt_optimization.json",
		  "{\"optimization\": {\"final_geometry\": {\"symbols\": [\"H\"], \"coordinates\": [0, 0, "
		  "0]}}}");
	Loaded other(output);
	CHECK(other.Refused("do not match"));

	// Seven steps, the last of which is the final geometry.
	Loaded steps((inputs / "metalquicha/output_water_opt_optimization.json").string());
	CHECK(steps.result > 0);
	CHECK(steps.data.GetNumFrames() == 7);
	CHECK(Near(steps.At(0).GetEnergy(), -74.962005712279, 1e-9));
	CHECK(Near(steps.At(6).GetEnergy(), -74.9659012172957, 1e-9));
	Loaded bare(Write("bare.json",
					  "{\"optimization\": {\"final_energy\": -1.0, \"final_geometry\": "
					  "{\"atomic_numbers\": [1], \"coordinates\": [0, 0, 0]}}}"));
	CHECK(bare.result > 0 && bare.data.GetNumFrames() == 1);

	Copy("water.xyz", "multi");
	Copy("oh.xyz", "multi");
	Copy("ch4.xyz", "multi");
	Copy("multi.json", "multi");
	Loaded fewer(
		Write("multi/output_multi.json", "{\"multi\": {\"molecule_1\": {\"total_energy\": -1}}}"));
	CHECK(fewer.Refused("3 molecules"));
	Loaded three((inputs / "metalquicha/output_multi.json").string());
	CHECK(three.result > 0 && three.data.GetNumFrames() == 3);
	CHECK(Near(three.At(2).GetEnergy(), -39.72681011229848, 1e-9));

	Loaded mp2((inputs / "metalquicha/output_water_mp2.json").string());
	CHECK(mp2.result > 0);
	CHECK(Near(mp2.At(0).GetEnergy(), -74.99717327765904, 1e-10));
	CHECK(Near(mp2.At(0).GetEnergy(TypeOfEnergy::PT2Energy), -74.99717327765904, 1e-10));
	CHECK(Near(mp2.At(0).GetEnergy(TypeOfEnergy::RHFEnergy), -74.96200571227925, 1e-10));

	// The writer of both programs puts NaN in a string.
	Write("nan/h.json", Deck("{\"symbols\": [\"H\"], \"geometry\": [0, 0, 0]}"));
	Loaded nan(Write("nan/output_h.json",
					 "{\"h\": {\"total_energy\": \"NaN\", \"gradient\": [[0, \"Infinity\", 0]]}}"));
	CHECK(nan.result > 0);
	CHECK(nan.At(0).GetEnergy() == 0.0);
	CHECK(nan.At(0).GetMaxGradient() < 0.0f);
	Loaded rows(Write("nan/output_h.json", "{\"h\": {\"gradient\": [[0, 0, 0], [0, 0, 0]]}}"));
	CHECK(rows.Refused("2 entries where 1"));
	Loaded hessian(Write("nan/output_h.json", "{\"h\": {\"hessian\": [[0, 0], [0, 0], [0, 0]]}}"));
	CHECK(hessian.Refused("2 entries where 3"));
}

void TestUnrecognised() {
	const std::string deck = Input("metalquicha/water_hess.json");
	const std::string texts[] = {
		"{\"name\": \"sto-3g\", \"elements\": {\"1\": {\"electron_shells\": []}}}",
		"{\"molecules\": [1, 2]}",
		"{}",
		deck.substr(0, deck.size() / 2),
		"{ this is not JSON",
	};
	for (const std::string & text : texts) {
		Loaded unknown(Write("unknown.json", text));
		CHECK(unknown.Refused("Unable to determine the file type"));
	}
}

std::string Terco(const std::string & name) { return (inputs / "terco" / name).string(); }

/// A small terco result for H2 with its xyz beside it; rest is more members.
std::string Result(const std::string & geometry, const std::string & rest) {
	Write("result/h2.xyz", "2\n\nH 0 0 0\nH 0 0 0.74\n");
	return Write("result/h2.json", "{\"program\": \"terco\", \"status\": \"ok\", \"geometry\": \"" +
									   geometry + "\", \"charge\": 0, \"unpaired electrons\": 0, " +
									   rest + "}");
}

void TestTercoInput() {
	Loaded water(Terco("water_hess.toml"));
	CHECK(water.result > 0);
	CHECK(water.At(0).GetNumAtoms() == 3);
	CHECK(water.Multiplicity() == 1);
	Loaded oh(Terco("oh_grad.toml"));
	CHECK(oh.result > 0 && oh.Multiplicity() == 2);

	Write("toml/h.xyz", "1\n\nH 0 0 0\n");
	Loaded radical(Write("toml/h.toml", "[molecule]\ngeometry = \"h.xyz\"\n"));
	CHECK(radical.result > 0 && radical.Multiplicity() == 2);
	Loaded cation(Write("toml/ion.toml", "[molecule]\ngeometry = \"h.xyz\"\ncharge = 1\n"));
	CHECK(cation.result > 0 && cation.Charge() == 1 && cation.Multiplicity() == 1);
	Loaded missing(Write("toml/gone.toml", "[molecule]\ngeometry = \"gone.xyz\"\n"));
	CHECK(missing.Refused((scratch / "toml").string() + "/gone.xyz"));
	Loaded broken(Write("toml/broken.toml", "[molecule]\ngeometry = \"h.xyz\ncharge = 1\n"));
	CHECK(broken.Refused("not valid TOML"));
	Loaded wrong(Write("toml/type.toml", "[molecule]\ngeometry = \"h.xyz\"\ncharge = \"one\"\n"));
	CHECK(wrong.Refused("charge"));
	Write("toml/short.xyz", "3\n\nH 0 0 0\n");
	Loaded truncated(Write("toml/short.toml", "[molecule]\ngeometry = \"short.xyz\"\n"));
	CHECK(truncated.Refused("after 1 of 3"));
	Loaded other(Write("toml/other.toml", "[package]\nname = \"something\"\n"));
	CHECK(other.Refused("Unable to determine the file type"));
}

void TestTercoResults() {
	Loaded hess(Terco("water_hess_out.json"));
	CHECK(hess.result > 0);
	// water_traj.xyz lies beside it, but this run did not optimize.
	CHECK(hess.data.GetNumFrames() == 1);
	CHECK(Near(hess.At(0).GetEnergy(), -74.96302313846738, 1e-9));
	CHECK(Near(hess.At(0).GetMaxGradient(), 0.061428, 1e-5));
	const VibRec * vibs = hess.At(0).GetFrequencies();
	CHECK(vibs && vibs->Frequencies == (std::vector<std::string>{"2043.23", "4488.47", "4790.74"}));

	Loaded cc(Terco("water_ccsdt_out.json"));
	CHECK(cc.result > 0);
	CHECK(Near(cc.At(0).GetEnergy(), -75.01245080760056, 1e-9));
	CHECK(Near(cc.At(0).GetEnergy(TypeOfEnergy::RHFEnergy), -74.96302313846738, 1e-9));
	CHECK(Near(cc.At(0).GetEnergy(TypeOfEnergy::CCSDEnergy), -75.0123833163262, 1e-9));
	CHECK(Near(cc.At(0).GetEnergy(TypeOfEnergy::CCSDPTPEnergy), -75.01245080760056, 1e-9));

	// The gradient is in the standard frame of the group, and so is the
	// geometry shown with it, not the rotated one of the xyz file.
	Loaded symmetric(Terco("water_c2v_out.json"));
	CPoint3D atom;
	CHECK(symmetric.result > 0 && symmetric.At(0).GetAtomPosition(0, atom));
	CHECK(Near(atom.x, 0.0, 1e-5) && Near(atom.y, 0.0, 1e-5) && Near(atom.z, 0.1173, 1e-5));

	Loaded ts(Terco("hcn_ts_out.json"));
	const VibRec * saddle = ts.result > 0 ? ts.At(0).GetFrequencies() : nullptr;
	CHECK(saddle && saddle->Frequencies.size() == 3 && saddle->Frequencies.front() == "1248.97i");

	Loaded band(Terco("hcn_neb_out.json"));
	CHECK(band.result > 0 && band.data.GetNumFrames() == 9);
	CHECK(Near(band.At(0).GetEnergy(), -91.67520896767977, 1e-8));
	CHECK(Near(band.At(3).GetEnergy(), -91.5648511544011, 1e-8));
	for (long i = 0; i < 9; i++) CHECK((band.At(i).GetMaxGradient() > 0.0f) == (i == 3));

	Loaded refused(Terco("water_refused_out.json"));
	CHECK(refused.Refused("--uhf 0 is impossible with 9 electrons"));
}

void TestTercoOptimization() {
	Loaded optimised(Terco("water_opt_out.json"));
	CHECK(optimised.result > 0 && optimised.data.GetNumFrames() == 7);
	CHECK(Near(optimised.At(0).GetEnergy(), -74.96302313846738, 1e-9));
	CHECK(Near(optimised.At(6).GetEnergy(), -74.9659011922524, 1e-9));
	CHECK(optimised.At(6).GetNumberNormalModes() == 3);
	CHECK(optimised.At(0).GetNumberNormalModes() == 0);

	// Without its trajectory, or beside another run's: the optimised geometry.
	Write("opt/water.xyz", Input("terco/water.xyz"));
	const std::string output = Write("opt/water_opt_out.json", Input("terco/water_opt_out.json"));
	const std::string trajectories[] = {
		"",
		"3\n\nO 0 0 0\nH 0 1 0\nH 0 -1 0\n",
		Replaced(Input("terco/water_traj.xyz"), "3\nstep 1 ",
				 "3\nstep 0\nO 0 0 0\nH 0 1 0\nH 0 -1 0\n3\nstep 1 "),
		"not a trajectory\n",
	};
	for (const std::string & trajectory : trajectories) {
		if (!trajectory.empty()) Write("opt/water_traj.xyz", trajectory);
		Loaded alone(output);
		CPoint3D oxygen;
		CHECK(alone.result > 0 && alone.data.GetNumFrames() == 1);
		CHECK(alone.result > 0 && alone.At(0).GetAtomPosition(0, oxygen) &&
			  Near(oxygen.z, 0.150173, 1e-5));
	}
}

void TestTercoDamaged() {
	Loaded plain(Result("h2.xyz", "\"total energy\": -1.0"));
	CHECK(plain.result > 0 && Near(plain.At(0).GetEnergy(), -1.0, 1e-12));
	// The path as terco was given it need not exist here; its name is enough.
	Loaded moved(Result("/no/such/place/h2.xyz", "\"total energy\": -1.0"));
	CHECK(moved.result > 0);
	Loaded missing(Result("gone.xyz", "\"total energy\": -1.0"));
	CHECK(missing.Refused((scratch / "result").string() + "/gone.xyz"));
	Loaded rows(Result("h2.xyz", "\"gradient\": [[0, 0, 0]]"));
	CHECK(rows.Refused("1 entries where 2"));
	Loaded final(Result("h2.xyz", "\"optimization\": {\"final_geometry_angstrom\": [[0, 0, 0]]}"));
	CHECK(final.Refused("1 entries where 2"));
	Loaded nan(Result(
		"h2.xyz", "\"total energy\": \"NaN\", \"gradient\": [[0, 0, \"Infinity\"], [0, 0, 0]]"));
	CHECK(nan.result > 0);
	CHECK(nan.At(0).GetEnergy() == 0.0 && nan.At(0).GetMaxGradient() < 0.0f);
	const std::string whole = Input("terco/water_hess_out.json");
	Loaded truncated(Write("result/cut.json", whole.substr(0, whole.size() / 2)));
	CHECK(truncated.Refused("not valid JSON"));
}

TextFileType Detected(const std::string & path) {
	std::FILE * file = std::fopen(path.c_str(), "rb");
	CHECK(file != NULL);
	if (!file) return kUnknown;
	TextFileType type = kUnknown;
	{
		BufferFile buffer(file, false);
		type = buffer.GetFileType(path.c_str());
		CHECK(buffer.GetFilePos() == 0);
	}
	std::fclose(file);
	return type;
}

/// terco's --json path can have any name, and an output may be renamed.
void TestOtherNames() {
	Copy("water.xyz", "names");
	Copy("water_hess.json", "names");
	Write("names/h2.xyz", "2\n\nH 0 0 0\nH 0 0 0.74\n");
	const std::string mqc = Input("metalquicha/output_water_hess.json");
	const std::string terco =
		"\n  {\"program\": \"terco\", \"geometry\": \"h2.xyz\", \"total energy\": -1.0}";
	for (const char * name : {"run.out", "run.txt", "run", "r"}) {
		const std::string output = Write(std::string("names/mqc_") + name, mqc);
		CHECK(Detected(output) == kMqcOutputType);
		Loaded water(output);
		CHECK(water.result > 0 && water.At(0).GetNumberNormalModes() == 3);
		const std::string result = Write(std::string("names/terco_") + name, terco);
		CHECK(Detected(result) == kTercoOutputType);
		Loaded h2(result);
		CHECK(h2.result > 0 && h2.At(0).GetNumAtoms() == 2);
	}
	const std::string basis = "{\"name\": \"sto-3g\", \"elements\": {}}";
	for (const char * name : {"basis.out", "basis.txt", "basis"})
		CHECK(Detected(Write(std::string("names/") + name, basis)) == kUnknown);
	// Another program's JSON keeps the type its name gave it before.
	CHECK(Detected(Write("names/basis.xyz", basis)) == kXYZType);
}

/// The types the app's dialog offers for a file that was not recognised.
void TestChosenType() {
	Copy("water.xyz", "chosen");
	Copy("water_hess.json", "chosen");
	Write("chosen/h2.xyz", "2\n\nH 0 0 0\nH 0 0 0.74\n");
	struct Choice {
		const char * name;
		TextFileType type;
		std::string content;
		long atoms;
	};
	const Choice choices[] = {
		{"deck.dat", kMqcInputType, Input("metalquicha/water_hess.json"), 3},
		{"output.dat", kMqcOutputType, Input("metalquicha/output_water_hess.json"), 3},
		{"record.dat", kMqcOptimizationType,
		 Input("metalquicha/output_water_opt_optimization.json"), 3},
		{"input.dat", kTercoInputType, "[molecule]\ngeometry = \"h2.xyz\"\n", 2},
		{"result.dat", kTercoOutputType,
		 "{\"program\": \"terco\", \"geometry\": \"h2.xyz\", \"total energy\": -1.0}", 2},
	};
	for (const Choice & choice : choices) {
		Loaded chosen(Write(std::string("chosen/") + choice.name, choice.content), choice.type);
		CHECK(chosen.result > 0);
		CHECK(!chosen.reader.Aborted());
		CHECK(chosen.result > 0 && chosen.At(0).GetNumAtoms() == choice.atoms);
		if (choice.type == kTercoInputType || choice.type == kTercoOutputType) continue;
		Loaded cut(Write("chosen/cut.dat", choice.content.substr(0, choice.content.size() / 2)),
				   choice.type);
		CHECK(cut.reader.Aborted());
		CHECK(cut.Refused("not valid JSON"));
	}
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <golden inputs>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "core_program_readers_test: unable to load preferences\n");
		return 2;
	}
	inputs = argv[2];
	scratch = fs::temp_directory_path() /
			  ("mmp_program_readers_" + std::to_string(static_cast<unsigned long>(MMP_GETPID())));
	fs::create_directories(scratch);

	TestTrajectoryEnergies();
	TestMqcDeck();
	TestMqcVibrations();
	TestImaginaryFrequency();
	TestMqcOutput();
	TestUnrecognised();
	TestTercoInput();
	TestTercoResults();
	TestTercoOptimization();
	TestTercoDamaged();
	TestOtherNames();
	TestChosenType();

	std::error_code ec;
	fs::remove_all(scratch, ec);
	std::printf("%d failures\n", failures);
	return failures ? 1 : 0;
}
