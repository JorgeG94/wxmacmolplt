/*
 * The Universal Force Field (UniversalForceField.h, UffTyping.h): the atom types
 * and bond orders found with and without usable bond orders, energies next to
 * another program's, the gradient next to differences of the energy, and what
 * keeps a bad starting structure from blowing up.
 *
 * Usage: core_force_field_test <MacMolPlt.Prefs.xml>
 */

#include "CoreError.h"
#include "Frame.h"
#include "Globals.h"
#include "Prefs.h"
#include "TestPrefs.h"
#include "UniversalForceField.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int failures = 0;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

struct TestBond {
	long atom1, atom2;
	int order; ///< 1 to 3; 4 is aromatic, 0 a hydrogen bond
};

struct Molecule {
	std::string name;
	std::vector<int> elements;
	std::vector<double> coordinates;
	std::vector<TestBond> bonds;
	double energy = 0.0; ///< kcal/mol, where another program's is known
};

/// With the molecule's bonds, or with those the program guesses from the distances.
enum class Bonds { Given, Guessed };

void Fill(::Frame & frame, const Molecule & molecule, Bonds bonds = Bonds::Given) {
	const std::vector<double> & x = molecule.coordinates;
	for (std::size_t i = 0; i < molecule.elements.size(); i++)
		frame.AddAtom(molecule.elements[i],
					  CPoint3D(static_cast<float>(x[3 * i]), static_cast<float>(x[3 * i + 1]),
							   static_cast<float>(x[3 * i + 2])));
	if (bonds == Bonds::Guessed) {
		frame.SetBonds(gPreferences, false, nullptr, false);
		return;
	}
	for (const TestBond & bond : molecule.bonds)
		frame.AddBond(bond.atom1, bond.atom2, static_cast<BondOrder>(bond.order));
}

mmp::UniversalForceField ForceFieldOf(const Molecule & molecule, Bonds bonds = Bonds::Given) {
	::Frame frame(nullptr);
	Fill(frame, molecule, bonds);
	return mmp::UniversalForceField(frame);
}

/// The types of all atoms, separated by spaces.
std::string Types(const mmp::UniversalForceField & field) {
	std::string all;
	for (const mmp::UffParameters * type : field.Topology().types)
		all += (all.empty() ? "" : " ") + std::string(type->label);
	return all;
}

/// 0 when the atoms are not bonded.
double Order(const mmp::UniversalForceField & field, std::size_t a, std::size_t b) {
	for (const mmp::UffBond & bond : field.Topology().bonds)
		if (std::minmax(bond.atom1, bond.atom2) == std::minmax(a, b)) return bond.order;
	return 0.0;
}

bool Near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

/// Distorted structures and their energies from RDKit 2026.09.3
/// (UFFGetMoleculeForceField with vdwThresh 1000, so without a cutoff).
const std::vector<Molecule> kReferences = {
	// clang-format off
	{"propene", {6, 6, 6, 1, 1, 1, 1, 1, 1}, {-1.107, -0.066, 0.125, 0.276, 0.522, -0.031, 1.275, -0.246, -0.071, -1.291, -0.900, -0.612, -1.177, -0.486, 1.144, -1.845, 0.708, -0.069, 0.306, 1.630, -0.140, 2.282, 0.240, -0.277, 1.265, -1.357, -0.075}, {{0, 1, 1}, {1, 2, 2}, {0, 3, 1}, {0, 4, 1}, {0, 5, 1}, {1, 6, 1}, {2, 7, 1}, {2, 8, 1}}, 8.50961},
	{"methylamine", {6, 7, 1, 1, 1, 1, 1}, {-0.551, -0.036, 0.024, 0.887, 0.013, -0.278, -0.952, 1.001, -0.025, -1.152, -0.612, -0.739, -0.787, -0.397, 1.037, 1.200, 0.863, 0.025, 1.361, -0.780, 0.036}, {{0, 1, 1}, {0, 2, 1}, {0, 3, 1}, {0, 4, 1}, {1, 5, 1}, {1, 6, 1}}, 12.16562},
	{"dimethyl sulfoxide", {6, 16, 8, 6, 1, 1, 1, 1, 1, 1}, {1.483, -0.084, -0.417, -0.059, 0.809, -0.434, -0.040, 1.846, 0.632, -1.462, -0.248, -0.019, 1.476, -0.762, 0.461, 2.259, 0.613, -0.386, 1.554, -0.697, -1.332, -2.164, -0.310, -0.905, -1.028, -1.308, 0.250, -1.997, 0.158, 0.816}, {{0, 1, 1}, {1, 2, 2}, {1, 3, 1}, {0, 4, 1}, {0, 5, 1}, {0, 6, 1}, {3, 7, 1}, {3, 8, 1}, {3, 9, 1}}, 8.80938},
	{"trimethylphosphine", {6, 15, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1}, {1.775, -0.206, -0.168, 0.025, 0.001, -0.618, -0.796, 1.578, -0.079, -0.973, -1.316, 0.149, 1.874, -0.525, 0.879, 2.208, -1.133, -0.800, 2.343, 0.719, -0.406, -0.139, 2.484, -0.314, -1.030, 1.499, 0.909, -1.682, 1.651, -0.696, -1.912, -0.864, 0.466, -1.115, -2.192, -0.483, -0.491, -1.596, 1.142}, {{0, 1, 1}, {1, 2, 1}, {1, 3, 1}, {0, 4, 1}, {0, 5, 1}, {0, 6, 1}, {2, 7, 1}, {2, 8, 1}, {2, 9, 1}, {3, 10, 1}, {3, 11, 1}, {3, 12, 1}}, 41.69280},
	{"hydrogen peroxide", {8, 8, 1, 1}, {-0.607, -0.405, -0.249, 0.646, -0.410, 0.227, -0.911, 0.429, -0.671, 0.896, 0.471, 0.544}, {{0, 1, 1}, {0, 2, 1}, {1, 3, 1}}, 9.07625},
	{"indole", {6, 6, 6, 6, 7, 6, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1}, {1.943, 1.023, -0.110, 2.192, -0.359, -0.035, 0.997, -1.236, 0.061, -0.238, -0.700, 0.011, -1.460, -1.375, 0.141, -2.382, -0.422, 0.099, -1.788, 0.903, 0.062, -0.436, 0.659, -0.051, 0.651, 1.477, -0.158, 2.845, 1.621, -0.242, 3.218, -0.749, -0.124, 1.316, -2.286, 0.080, -1.613, -2.338, 0.215, -3.424, -0.492, 0.165, -2.250, 1.805, -0.030, 0.505, 2.556, -0.149}, {{0, 1, 2}, {1, 2, 1}, {2, 3, 2}, {3, 4, 1}, {4, 5, 1}, {5, 6, 2}, {6, 7, 1}, {7, 8, 2}, {8, 0, 1}, {7, 3, 1}, {0, 9, 1}, {1, 10, 1}, {2, 11, 1}, {4, 12, 1}, {5, 13, 1}, {6, 14, 1}, {8, 15, 1}}, 75.90692},
	{"acetonitrile", {6, 6, 7, 1, 1, 1}, {-0.500, 0.027, 0.011, 1.006, 0.024, 0.057, 2.086, 0.009, 0.097, -0.854, -0.736, -0.756, -0.887, -0.279, 0.988, -0.823, 0.966, -0.342}, {{0, 1, 1}, {1, 2, 3}, {0, 3, 1}, {0, 4, 1}, {0, 5, 1}}, 8.72195},
	// clang-format on
};

/// A regular hexagon of carbons, 1.39 Angstrom apart, and its hydrogens.
Molecule Benzene(int firstOrder, int secondOrder) {
	Molecule molecule;
	molecule.name = "benzene";
	for (int shell = 0; shell < 2; shell++)
		for (int i = 0; i < 6; i++) {
			const double angle = i * std::acos(-1.0) / 3.0, r = shell == 0 ? 1.39 : 2.48;
			molecule.elements.push_back(shell == 0 ? 6 : 1);
			molecule.coordinates.insert(molecule.coordinates.end(),
										{r * std::cos(angle), r * std::sin(angle), 0.0});
		}
	for (long i = 0; i < 6; i++) {
		molecule.bonds.push_back({i, (i + 1) % 6, i % 2 == 0 ? firstOrder : secondOrder});
		molecule.bonds.push_back({i, i + 6, 1});
	}
	return molecule;
}

const std::string kBenzeneTypes = "C_R C_R C_R C_R C_R C_R H_ H_ H_ H_ H_ H_";

void TestBenzene() {
	// The guess gives six single bonds, which is what the typing is there to survive.
	::Frame guessed(nullptr);
	Fill(guessed, Benzene(1, 1), Bonds::Guessed);
	CHECK(guessed.GetNumBonds() == 12);
	for (long i = 0; i < guessed.GetNumBonds(); i++)
		CHECK(guessed.GetBondOrder(i) == BondOrder::kSingleBond);

	const std::vector<mmp::UniversalForceField> fields = {
		mmp::UniversalForceField(guessed), ForceFieldOf(Benzene(1, 2)), ForceFieldOf(Benzene(2, 1)),
		ForceFieldOf(Benzene(4, 4))};
	const std::vector<double> x = Benzene(1, 1).coordinates;
	for (const mmp::UniversalForceField & field : fields) {
		CHECK(Types(field) == kBenzeneTypes);
		for (std::size_t i = 0; i < 6; i++) CHECK(Order(field, i, (i + 1) % 6) == 1.5);
		CHECK(Near(field.Evaluate(x).energy.Total(), fields[0].Evaluate(x).energy.Total(), 1e-9));
	}
}

/// Carbons pulled out of the plane of their neighbours, with nothing but single bonds
void TestPuckeredRing() {
	Molecule ring = Benzene(1, 1);
	for (std::size_t i : {0, 3}) ring.coordinates[3 * i + 2] = 0.45;
	CHECK(Types(ForceFieldOf(ring)) == kBenzeneTypes);
	// Six CH groups none of which is flat are a cyclohexane without all its hydrogens.
	for (std::size_t i = 0; i < 6; i++) ring.coordinates[3 * i + 2] = i % 2 == 0 ? 0.3 : -0.3;
	CHECK(Types(ForceFieldOf(ring)) == "C_3 C_3 C_3 C_3 C_3 C_3 H_ H_ H_ H_ H_ H_");
}

/// Planar and trigonal, with whatever orders are given.
Molecule Trigonal(int centre, int a, int b, int c, int orderA, int orderB, int orderC) {
	return {"",
			{centre, a, b, c},
			{0.0, 0.0, 0.0, 1.25, 0.0, 0.0, -0.625, 1.0825, 0.0, -0.75, -1.299, 0.0},
			{{0, 1, orderA}, {0, 2, orderB}, {0, 3, orderC}}};
}

void TestOxygens() {
	// A carboxylate and a nitro group, whichever way their double bond was drawn
	for (int centre : {6, 7})
		for (const std::vector<int> & orders :
			 {std::vector<int>{1, 1}, {2, 1}, {1, 2}, {2, 2}, {3, 1}}) {
			const auto field = ForceFieldOf(Trigonal(centre, 8, 8, 6, orders[0], orders[1], 1));
			CHECK(Types(field) == (centre == 6 ? "C_R O_2 O_2 C_3" : "N_R O_2 O_2 C_3"));
			CHECK(Order(field, 0, 1) == 1.5 && Order(field, 0, 2) == 1.5);
			CHECK(Order(field, 0, 3) == 1.0);
		}
	// A short C=O can be taken for a triple bond.
	for (int order : {1, 2, 3}) {
		const auto field = ForceFieldOf(Trigonal(6, 8, 1, 1, order, 1, 1));
		CHECK(Types(field) == "C_2 O_2 H_ H_");
		CHECK(Order(field, 0, 1) == 2.0);
	}
	const auto amide =
		ForceFieldOf(Molecule{"formamide",
							  {6, 8, 7, 1, 1, 1},
							  {0.0, 0.0, 0.0, 1.2, 0.0, 0.0, -0.7, 1.15, 0.0, -0.6, -0.9, 0.0, -1.7,
							   1.15, 0.0, -0.2, 2.0, 0.0},
							  {{0, 1, 2}, {0, 2, 1}, {0, 3, 1}, {2, 4, 1}, {2, 5, 1}}});
	CHECK(Types(amide) == "C_R O_2 N_R H_ H_ H_");
	CHECK(Order(amide, 0, 2) == 1.41);
}

void TestOtherTypes() {
	const std::vector<std::pair<std::string, std::string>> expected = {
		{"propene", "C_3 C_2 C_2 H_ H_ H_ H_ H_ H_"},
		{"methylamine", "C_3 N_3 H_ H_ H_ H_ H_"},
		{"dimethyl sulfoxide", "C_3 S_3+4 O_2 C_3 H_ H_ H_ H_ H_ H_"},
		{"trimethylphosphine", "C_3 P_3+3 C_3 C_3 H_ H_ H_ H_ H_ H_ H_ H_ H_"},
		{"hydrogen peroxide", "O_3 O_3 H_ H_"},
		{"indole", "C_R C_R C_R C_R N_R C_R C_R C_R C_R H_ H_ H_ H_ H_ H_ H_"},
		{"acetonitrile", "C_3 C_1 N_1 H_ H_ H_"}};
	CHECK(expected.size() == kReferences.size());
	for (std::size_t i = 0; i < std::min(expected.size(), kReferences.size()); i++) {
		CHECK(kReferences[i].name == expected[i].first);
		CHECK(Types(ForceFieldOf(kReferences[i])) == expected[i].second);
	}
	// Three bonds of a carbon that is not flat, as in a structure not finished yet
	Molecule methyl = Trigonal(6, 1, 1, 1, 1, 1, 1);
	methyl.coordinates[2] = 0.45;
	CHECK(Types(ForceFieldOf(methyl)) == "C_3 H_ H_ H_");
	CHECK(Types(ForceFieldOf({"iron", {26}, {0.0, 0.0, 0.0}, {}})) == "Fe3+2");
}

/// Hydrogen bonds are no bonds, and a pair listed twice is one bond.
void TestBondList() {
	const Molecule once = {"",
						   {8, 1, 1, 8},
						   {0.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0, 2.8, 0.0, 0.0},
						   {{0, 1, 1}, {0, 2, 1}}};
	Molecule more = once;
	more.bonds.push_back({1, 3, 0});
	more.bonds.push_back({1, 0, 1});
	const auto field = ForceFieldOf(more);
	CHECK(Types(field) == "O_3 H_ H_ O_3");
	CHECK(field.Topology().bonds.size() == 2);
	CHECK(field.Evaluate(more.coordinates).energy.Total() ==
		  ForceFieldOf(once).Evaluate(once.coordinates).energy.Total());
}

void TestReferenceEnergies() {
	for (const Molecule & molecule : kReferences) {
		const double energy = ForceFieldOf(molecule).Evaluate(molecule.coordinates).energy.Total();
		if (Near(energy, molecule.energy, 1.0e-4)) continue;
		std::printf("FAIL  %s: %.5f kcal/mol, not %.5f\n", molecule.name.c_str(), energy,
					molecule.energy);
		failures++;
	}
}

void CheckGradient(const Molecule & molecule) {
	const mmp::UniversalForceField field = ForceFieldOf(molecule);
	const std::vector<double> & x = molecule.coordinates;
	const std::vector<double> gradient = field.Evaluate(x).gradient;
	CHECK(gradient.size() == x.size());
	const double step = 1.0e-5;
	double worst = 0.0, largest = 1.0;
	for (std::size_t i = 0; i < x.size(); i++) {
		std::vector<double> moved = x;
		moved[i] = x[i] + step;
		const double above = field.Evaluate(moved).energy.Total();
		moved[i] = x[i] - step;
		const double below = field.Evaluate(moved).energy.Total();
		worst = std::max(worst, std::fabs((above - below) / (2.0 * step) - gradient[i]));
		largest = std::max(largest, std::fabs(gradient[i]));
	}
	if (!(worst < 1.0e-6 * largest)) {
		std::printf("FAIL  gradient of %s: off by %g of %g\n", molecule.name.c_str(), worst,
					largest);
		failures++;
	}
	// Neither moving nor turning the molecule changes its energy.
	double force[3] = {}, torque[3] = {};
	for (std::size_t i = 0; i < x.size(); i += 3)
		for (std::size_t c = 0; c < 3; c++) {
			const std::size_t d = (c + 1) % 3, e = (c + 2) % 3;
			force[c] += gradient[i + c];
			torque[c] += x[i + d] * gradient[i + e] - x[i + e] * gradient[i + d];
		}
	for (std::size_t c = 0; c < 3; c++)
		CHECK(Near(force[c], 0.0, 1.0e-9 * largest) && Near(torque[c], 0.0, 1.0e-9 * largest));
}

const Molecule kFluorides[] = {
	{"phosphorus pentafluoride",
	 {15, 9, 9, 9, 9, 9},
	 {0.0, 0.0, 0.0, 1.5, 0.2, 0.0, -1.0, 1.0, 0.3, -0.5, -1.4, 0.0, 0.2, 0.0, 1.6, 0.0, 0.3, -1.5},
	 {{0, 1, 1}, {0, 2, 1}, {0, 3, 1}, {0, 4, 1}, {0, 5, 1}}},
	{"sulfur hexafluoride",
	 {16, 9, 9, 9, 9, 9, 9},
	 {0.0, 0.0, 0.0, 1.5, 0.2, 0.0, -1.5, 0.1, 0.3, -0.1, -1.4,
	  0.0, 0.2, 1.5, 0.1, 0.2, 0.0, 1.6,  0.0, 0.3, -1.5},
	 {{0, 1, 1}, {0, 2, 1}, {0, 3, 1}, {0, 4, 1}, {0, 5, 1}, {0, 6, 1}}}};

void TestGradients() {
	for (const Molecule & molecule : kReferences) CheckGradient(molecule);
	for (const Molecule & molecule : kFluorides) CheckGradient(molecule);

	// A torsion that is fading out: H-O-O of 175 degrees
	const double bend = 175.0 * std::acos(-1.0) / 180.0;
	CheckGradient(
		{"bent open peroxide",
		 {8, 8, 1, 1},
		 {0.0, 0.0, 0.0, 1.4, 0.0, 0.0, std::cos(bend), std::sin(bend), 0.0, 1.7, 0.4, 0.8},
		 {{0, 1, 1}, {0, 2, 1}, {1, 3, 1}}});
	// Two fluorines nearly on top of each other, and two neon atoms inside each other
	CheckGradient({"collapsed boron trifluoride",
				   {5, 9, 9, 9},
				   {0.0, 0.0, 0.0, 1.3, 0.0, 0.0, 1.25, 0.2, 0.1, -0.7, -1.1, 0.0},
				   {{0, 1, 1}, {0, 2, 1}, {0, 3, 1}}});
	CheckGradient({"overlapping neon", {10, 10}, {0.0, 0.0, 0.0, 0.3, 0.2, 0.1}, {}});
}

/// The forces drive apart what a bad structure has put together.
void TestCollapsed() {
	const Molecule fluoride = {"",
							   {5, 9, 9, 9},
							   {0.0, 0.0, 0.0, 1.3, 0.1, 0.0, 1.3, -0.1, 0.0, -1.3, 0.0, 0.0},
							   {{0, 1, 1}, {0, 2, 1}, {0, 3, 1}}};
	const std::vector<double> gradient =
		ForceFieldOf(fluoride).Evaluate(fluoride.coordinates).gradient;
	CHECK(gradient[4] < -1.0 && gradient[7] > 1.0);

	const Molecule neon = {"", {10, 10}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {}};
	const auto same = ForceFieldOf(neon).Evaluate(neon.coordinates);
	CHECK(std::isfinite(same.energy.Total()) && same.energy.Total() > 100.0);
	CHECK(std::isfinite(same.gradient[0]) && same.gradient[0] > 1.0);
	CHECK(same.gradient[3] == -same.gradient[0]);

	Molecule everything = Benzene(2, 1);
	std::fill(everything.coordinates.begin(), everything.coordinates.end(), 0.0);
	for (double value : ForceFieldOf(everything).Evaluate(everything.coordinates).gradient)
		CHECK(std::isfinite(value));
}

void TestRefused() {
	const auto refused = [](const Molecule & molecule) {
		try {
			ForceFieldOf(molecule);
		} catch (const mmp::Error & error) {
			return std::string(error.what()).find("atom 2") != std::string::npos;
		}
		return false;
	};
	CHECK(refused({"", {1, 104}, {0.0, 0.0, 0.0, 1.0, 0.0, 0.0}, {}}));
	CHECK(refused(
		{"", {1, 1}, {0.0, 0.0, 0.0, std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}, {}}));
	bool thrown = false;
	try {
		ForceFieldOf(Benzene(1, 2)).Evaluate(std::vector<double>(35));
	} catch (const std::invalid_argument &) {
		thrown = true;
	}
	CHECK(thrown);
	CHECK(ForceFieldOf(Molecule()).Evaluate({}).energy.Total() == 0.0);
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2 || !LoadTestPreferences(argv[1])) {
		std::printf("usage: core_force_field_test <MacMolPlt.Prefs.xml>\n");
		return 2;
	}
	TestBenzene();
	TestPuckeredRing();
	TestOxygens();
	TestOtherTypes();
	TestBondList();
	TestReferenceEnergies();
	TestGradients();
	TestCollapsed();
	TestRefused();
	std::printf("%s\n", failures ? "force field tests failed" : "force field tests passed");
	return failures ? 1 : 0;
}
