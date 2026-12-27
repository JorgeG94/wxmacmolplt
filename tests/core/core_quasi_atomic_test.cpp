/*
 * Checks what the labels of quasi-atomic orbitals are read as, and which
 * orbital each one is found to be bonded to.
 *
 * Usage: core_quasi_atomic_test
 */

#include "Globals.h"
#include "MyTypes.h"
#include "BFiles.h"
#include "BasisSet.h"
#include "Frame.h"
#include "QuasiAtomicOrbitals.h"

#include <cstdio>
#include <string>
#include <vector>

using mmp::QuasiAtomicOrbital;

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// An orbital of a set: its label and its coefficients, s x y z of each atom.
struct TestOrbital {
	std::string label;
	std::vector<float> vector;
};

static OrbitalRec SetOf(const std::vector<TestOrbital> & orbitals) {
	const long functions = orbitals.empty() ? 0 : static_cast<long>(orbitals[0].vector.size());
	OrbitalRec set(static_cast<long>(orbitals.size()), 0, functions);
	set.SymType.clear();
	set.Vectors.clear();
	for (const TestOrbital & orbital : orbitals) {
		set.SymType.push_back(orbital.label);
		set.Vectors.insert(set.Vectors.end(), orbital.vector.begin(), orbital.vector.end());
	}
	return set;
}

static std::vector<QuasiAtomicOrbital> Labels(const std::vector<std::string> & labels) {
	std::vector<TestOrbital> orbitals;
	for (const std::string & label : labels) orbitals.push_back({label, {1.0f}});
	return mmp::QuasiAtomicOrbitalsOf(SetOf(orbitals), 12);
}

static void CheckLabels() {
	const struct {
		const char *label, *center, *partner, *kind;
	} cases[] = {
		{"core", "", "", "core"},
		{"O1-H2_sigma", "O1", "H2", "sigma bond"},
		{"C10-C9_pi", "C10", "C9", "pi bond"},
		{"Cl3_p-lone", "Cl3", "", "p lone pair"},
		{"N1-B2_s-lone_bnd", "N1", "B2", "s lone pair in a bond"},
		{"B2-N1_empty_bnd", "B2", "N1", "empty, in a bond"},
		{"O1_radical", "O1", "", "radical"},
		{"O1_part-lone", "O1", "", "partial lone pair"},
		{"O1_part-empty", "O1", "", "partly empty"},
		{"Li1_empty", "Li1", "", "empty"},
		{"Fe1_unclassed", "Fe1", "", "not classified"},
	};
	std::vector<std::string> labels;
	for (const auto & c : cases) labels.push_back(c.label);
	const std::vector<QuasiAtomicOrbital> read = Labels(labels);
	Check(read.size() == labels.size(), "every label metalquicha writes is known");
	if (read.size() != labels.size()) return;
	for (std::size_t i = 0; i < labels.size(); i++) {
		const std::string center = read[i].center ? read[i].center->name : "";
		const std::string partner = read[i].partner ? read[i].partner->name : "";
		Check(center == cases[i].center && partner == cases[i].partner &&
				  mmp::KindName(read[i]) == cases[i].kind,
			  labels[i] + " is " + center + " " + partner + " " + mmp::KindName(read[i]));
	}
	Check(read[2].center->atom == 9 && read[2].partner->atom == 8, "atoms count from 0");

	for (const char * other : {"A1", "1a1", "a_g", "B1_u", "H1_", "_pi", "O1-_pi", "O0_pi",
							   "O13_pi", "O99999999999999999999_pi", "o1_pi", "O1_delta", ""})
		Check(Labels({"O1_p-lone", other}).empty(),
			  std::string("not a set of quasi-atomic orbitals: \"") + other + "\"");
	Check(Labels({"core", "core"}).empty(), "core orbitals alone are not quasi-atomic");
	Check(Labels({}).empty(), "an empty set");
}

/// Two nitrogen atoms along z, each with an s and a p shell.
struct TwoAtoms {
	Frame frame{nullptr};
	BasisSet basis{2, 4};
	TwoAtoms() {
		frame.AddAtom(7, CPoint3D(0.0f, 0.0f, 0.0f));
		frame.AddAtom(7, CPoint3D(0.0f, 0.0f, 1.1f));
		basis.Shells.clear();
		for (const short type : {SShell, PShell, SShell, PShell}) {
			BasisShell shell;
			shell.ShellType = type;
			shell.NumPrims = 1;
			shell.Exponent = {0.6f};
			shell.InputCoef = {1.0f};
			shell.NormCoef = {1.0f};
			basis.Shells.push_back(shell);
		}
		basis.NumShells = 4;
		basis.NumFuncs = 8;
		basis.BasisMap = {0, 1, 2, 3};
		basis.MapLength = 2;
	}
	/// The partner of each orbital, from 0; "-" without one and "'" for the opposite sign.
	std::string Partners(const std::vector<TestOrbital> & orbitals) const {
		const OrbitalRec set = SetOf(orbitals);
		const std::vector<QuasiAtomicOrbital> quaos = mmp::QuasiAtomicOrbitalsOf(set, 2);
		std::string result;
		for (std::size_t i = 0; i < quaos.size(); i++) {
			const auto partner = mmp::FindBondPartner(quaos, i, frame, set, basis);
			result += partner ? std::to_string(partner->orbital) : "-";
			if (partner && partner->oppositeSign) result += "'";
		}
		return result;
	}
};

static void CheckPartners() {
	const TwoAtoms atoms;
	// The two pi bonds have the same label; orbital 3 has the sign of the other lobe.
	std::string found = atoms.Partners({{"N1-N2_pi", {0, 1, 0, 0, 0, 0, 0, 0}},
										{"N1-N2_pi", {0, 0, 1, 0, 0, 0, 0, 0}},
										{"N2-N1_pi", {0, 0, 0, 0, 0, 0, 1, 0}},
										{"N2-N1_pi", {0, 0, 0, 0, 0, -1, 0, 0}},
										{"N1_s-lone", {1, 0, 0, 0, 0, 0, 0, 0}}});
	Check(found == "3'210'-", "pi orbitals pair by direction: " + found);

	// Bent bonds: the lobes on the same side of the axis belong together.
	found = atoms.Partners({{"N1-N2_sigma", {0.5f, 0.6f, 0, 0.6f, 0, 0, 0, 0}},
							{"N1-N2_sigma", {0.5f, -0.6f, 0, 0.6f, 0, 0, 0, 0}},
							{"N2-N1_sigma", {0, 0, 0, 0, 0.5f, -0.6f, 0, -0.6f}},
							{"N2-N1_sigma", {0, 0, 0, 0, 0.5f, 0.6f, 0, -0.6f}}});
	Check(found == "3210", "bent bonds pair by side: " + found);

	// A donated pair has a different kind at each end.
	found = atoms.Partners({{"N1-N2_p-lone_bnd", {0.5f, 0, 0, 0.8f, 0, 0, 0, 0}},
							{"N2-N1_empty_bnd", {0, 0, 0, 0, 0.5f, 0, 0, -0.8f}},
							{"N2_radical", {0, 0, 0, 0, 0, 1, 0, 0}}});
	Check(found == "10-", "a donated pair: " + found);

	// Without an orbital that fits, there is none.
	found = atoms.Partners({{"N1-N2_sigma", {0.5f, 0, 0, 0.8f, 0, 0, 0, 0}},
							{"N2-N1_pi", {0, 0, 0, 0, 0, 1, 0, 0}},
							{"N2_p-lone", {0, 0, 0, 0, 0, 0, 1, 0}}});
	Check(found == "---", "kinds that do not fit: " + found);

	// Damaged input: fewer coefficients than orbitals
	OrbitalRec set =
		SetOf({{"N1-N2_pi", {0, 1, 0, 0, 0, 0, 0, 0}}, {"N2-N1_pi", {0, 0, 0, 0, 0, 1, 0, 0}}});
	const std::vector<QuasiAtomicOrbital> quaos = mmp::QuasiAtomicOrbitalsOf(set, 2);
	set.Vectors.resize(8);
	Check(!mmp::FindBondPartner(quaos, 0, atoms.frame, set, atoms.basis), "missing coefficients");
	Check(!mmp::FindBondPartner(quaos, 7, atoms.frame, set, atoms.basis), "no such orbital");
}

/// In a ring the strongest bond an orbital names can be with an atom that names another.
static void CheckDelocalized() {
	const TwoAtoms atoms;
	OrbitalRec set =
		SetOf({{"N1-N2_pi", {0, 1, 0, 0, 0, 0, 0, 0}}, {"N2-C3_pi", {0, 0, 0, 0, 0, 1, 0, 0}}});
	const auto quaos = mmp::QuasiAtomicOrbitalsOf(set, 3);
	const auto partner = mmp::FindBondPartner(quaos, 0, atoms.frame, set, atoms.basis);
	Check(partner && partner->orbital == 1, "a partner that names a third atom");
	Check(!mmp::FindBondPartner(quaos, 1, atoms.frame, set, atoms.basis),
		  "an atom that is not in the frame");
}

int main() {
	CheckLabels();
	CheckPartners();
	CheckDelocalized();
	printf("%d failure(s)\n", gFailures);
	return gFailures ? 1 : 0;
}
