/*
 * Editing and building with a z-matrix (ZMatrix.h): choosing reference atoms, adding
 * atoms and reading z-matrices from text.
 *
 * Usage: core_zmatrix_test <MacMolPlt.Prefs.xml>
 */

#include "Frame.h"
#include "GlobalExceptions.h"
#include "Internals.h"
#include "Math3D.h"
#include "MoleculeData.h"
#include "TestPrefs.h"
#include "ZMatrix.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

const char * const kEthanol = "C\n"
							  "C 1 1.512\n"
							  "O 2 1.425 1 107.8\n"
							  "H 3 0.960 2 108.5 1 180.0\n"
							  "H 2 1.095 1 110.2 3 120.8\n"
							  "H 2 1.095 1 110.2 3 -120.8\n"
							  "H 1 1.090 2 110.4 3 180.0\n"
							  "H 1 1.090 2 110.6 7 120.0\n"
							  "H 1 1.090 2 110.6 7 -120.0\n";

std::unique_ptr<MoleculeData> Read(const std::string & text) {
	return mmp::ReadZMatrixText(text, *gPreferences);
}

/// What reading text fails with; empty when it does not.
std::string Refusal(const std::string & text) {
	try {
		Read(text);
	} catch (const DataError & error) {
		return error.what();
	}
	return std::string();
}

std::vector<CPoint3D> Places(const MoleculeData & data) {
	std::vector<CPoint3D> places;
	for (const mpAtom & atom : data.GetCurrentFramePtr()->GetAtoms())
		places.push_back(atom.Position);
	return places;
}

/// The largest difference of a distance between two of the first `count` atoms.
float Difference(const std::vector<CPoint3D> & a, const std::vector<CPoint3D> & b,
				 std::size_t count) {
	if (a.size() < count || b.size() < count) return 1.0e10f;
	float largest = 0.0f;
	for (std::size_t i = 0; i < count; i++)
		for (std::size_t j = 0; j < i; j++)
			largest =
				std::max(largest, std::fabs((a[i] - a[j]).Magnitude() - (b[i] - b[j]).Magnitude()));
	return largest;
}

float Moved(const std::vector<CPoint3D> & a, const std::vector<CPoint3D> & b, std::size_t count) {
	float largest = 0.0f;
	for (std::size_t i = 0; i < count; i++) largest = std::max(largest, (a[i] - b[i]).Magnitude());
	return largest;
}

std::array<long, 3> References(MoleculeData & data, long atom) {
	const MOPacInternals & zmatrix = mmp::CurrentZMatrix(data);
	return {zmatrix.GetConnection(atom, 0), zmatrix.GetConnection(atom, 1),
			zmatrix.GetConnection(atom, 2)};
}

void TestText() {
	const std::unique_ptr<MoleculeData> ethanol = Read(kEthanol);
	const std::vector<CPoint3D> places = Places(*ethanol);
	Check(places.size() == 9 && std::fabs((places[3] - places[2]).Magnitude() - 0.96f) < 1.0e-4f,
		  "a z-matrix without variables is read");
	Check(ethanol->GetCurrentFramePtr()->GetNumBonds() == 8, "its bonds are found");

	const std::string water = "O\nH 1 0.96\nH 1 0.96 2 104.5\n";
	const std::vector<CPoint3D> expected = Places(*Read(water));
	const std::pair<const char *, std::string> forms[] = {
		{"GAMESS variables", "O\nH 1 r\nH 1 r 2 a\n\nr=0.96\na=104.5\n"},
		{"spaces around the equals sign", "O\nH 1 r\nH 1 r 2 a\n\nr = 0.96\na = 104.5\n"},
		{"Gaussian variables", "0 1\nO\nH 1 r\nH 1 r 2 a\nVariables:\nr 0.96\na 104.5\n"},
		{"variables and constants",
		 "O\nH 1 r\nH 1 r 2 a\n\nVariables:\nr 0.96\n\nConstants:\na 104.5"},
		{"commas", "O\nH,1,0.96\nH,1,0.96,2,104.5\n"},
		{"Windows line ends", "O\r\nH 1 r\r\nH 1 r 2 104.5\r\n\r\nr=0.96\r\n"},
		{"blank lines before it", "\n \n" + water},
		{"no line end", water.substr(0, water.size() - 1)},
		{"a $DATA group",
		 " $CONTRL COORD=ZMT $END\n $DATA\nWater\nC1\n" + water + " $END\n $SCF $END\n"},
	};
	for (const auto & [name, text] : forms) {
		const std::string refusal = Refusal(text);
		Check(refusal.empty() && Difference(Places(*Read(text)), expected, 3) < 1.0e-4f,
			  std::string("read with ") + name + " " + refusal);
	}
	for (const char * text : {"", "\n\n", "0 1\n", " $DATA\ntitle", " $DATA\ntitle\nC1\n $END"})
		Check(Refusal(text) == "there is no z-matrix in the text",
			  std::string("no z-matrix is said to be in: ") + text);
	Check(Refusal("X\n").find("dummy") != std::string::npos, "a lone dummy atom is no molecule");
	Check(Refusal("\n0 1\nO\nH 1 0.96\nH 1 0.96 5 104.5\n").rfind("line 5: ", 0) == 0,
		  "an error names the line of the text");
	Check(Refusal("O 0.0 0.0 0.0\nH 0.0 0.0 0.96\n").rfind("line 1: the first atom", 0) == 0,
		  "Cartesian coordinates are refused");
	Check(Refusal("O\nH 1 r\n\nq=1\n").rfind("line 2: no value is given for r", 0) == 0,
		  "a variable without a value is named");
}

void TestApply() {
	MoleculeData data(nullptr);
	Check(mmp::ApplyZMatrix(data, *Read(kEthanol), *gPreferences) &&
			  Difference(Places(data), Places(*Read(kEthanol)), 9) < 1.0e-4f &&
			  data.GetCurrentFramePtr()->GetNumBonds() == 8,
		  "an empty frame gets the atoms and bonds");
	Check(References(data, 7) == std::array<long, 3>{0, 1, 6}, "and the reference atoms");
	std::string turned(kEthanol);
	turned.replace(turned.find("1 180.0"), 7, "1 60.00");
	const std::vector<CPoint3D> before = Places(data);
	Check(mmp::ApplyZMatrix(data, *Read(turned), *gPreferences) &&
			  Difference(Places(data), Places(*Read(turned)), 9) < 1.0e-3f,
		  "the same elements get the new places");
	Check(Moved(before, Places(data), 3) < 0.3f, "and stay about where they were");
	const std::vector<CPoint3D> now = Places(data);
	Check(!mmp::ApplyZMatrix(data, *Read("O\nH 1 0.96\n"), *gPreferences) &&
			  !mmp::ApplyZMatrix(data, *Read("N" + std::string(kEthanol + 1)), *gPreferences) &&
			  Places(data).size() == 9 && Moved(now, Places(data), 9) == 0.0f,
		  "other elements are refused and change nothing");
}

void TestReferences() {
	const std::unique_ptr<MoleculeData> data = Read(kEthanol);
	const std::vector<CPoint3D> before = Places(*data);
	Check(mmp::SetZMatrixReference(*data, 8, 2, 7) &&
			  References(*data, 8) == std::array<long, 3>{0, 1, 7},
		  "a reference is set");
	Check(mmp::SetZMatrixReference(*data, 8, 2, 0) &&
			  References(*data, 8) == std::array<long, 3>{7, 1, 0},
		  "one that is already used changes places");
	Check(std::fabs(mmp::CurrentZMatrix(*data).GetValue(8, 0) -
					(before[8] - before[7]).Magnitude()) < 1.0e-5f,
		  "the values follow");
	Check(!mmp::SetZMatrixReference(*data, 8, 0, 8) && !mmp::SetZMatrixReference(*data, 2, 2, 0) &&
			  !mmp::SetZMatrixReference(*data, 9, 0, 1) &&
			  !mmp::SetZMatrixReference(*data, 3, 0, -1),
		  "references that cannot be are refused");

	mmp::ChooseReferencesFromBonds(*data);
	Check(References(*data, 3) == std::array<long, 3>{2, 1, 0} &&
			  References(*data, 4) == std::array<long, 3>{1, 0, 2} &&
			  References(*data, 6) == std::array<long, 3>{0, 1, 2} &&
			  References(*data, 7) == std::array<long, 3>{0, 1, 6} &&
			  References(*data, 8) == std::array<long, 3>{0, 1, 6},
		  "references follow the bonds, and a group shares its first atom");
	Check(Moved(before, Places(*data), 9) == 0.0f, "choosing references moves nothing");

	// Turning the first methyl hydrogen turns the methyl group.
	MOPacInternals & zmatrix = mmp::CurrentZMatrix(*data);
	zmatrix.SetValue(6, 2, 100.0f);
	zmatrix.InternalsToCartesians(data.get(), gPreferences, 6);
	const std::vector<CPoint3D> after = Places(*data);
	Check((after[7] - before[7]).Magnitude() > 0.5f && Moved(before, after, 6) == 0.0f &&
			  std::fabs((after[7] - after[8]).Magnitude() - (before[7] - before[8]).Magnitude()) <
				  1.0e-3f,
		  "turning one atom of a group turns the group and nothing else");
}

void TestLinear() {
	const std::string start = "C\nC 1 1.2\nC 2 1.46 1 180.0\nH 1 1.06 2 180.0 3 0\n";
	const std::unique_ptr<MoleculeData> data =
		Read(start + "H 3 1.09 2 110 1 0\nH 3 1.09 2 110 5 120\nH 3 1.09 2 110 5 -120\n");
	const auto withoutDihedral = [&data] {
		return mmp::AtomsWithoutDihedral(mmp::CurrentZMatrix(*data), *data->GetCurrentFramePtr());
	};
	Check(withoutDihedral() == std::vector<long>{3, 4}, "atoms placed from a line are found");
	mmp::ChooseReferencesFromBonds(*data);
	Check(withoutDihedral() == std::vector<long>{3, 4},
		  "references in a line are chosen only where there are no others");
	Check(References(*data, 6) == std::array<long, 3>{2, 1, 4}, "and avoided for the last atom");
}

/// Adds an atom where it is suggested, bonded to picked.
void Grow(MoleculeData & data, int element, const std::vector<long> & picked) {
	const Frame & frame = *data.GetCurrentFramePtr();
	mmp::AddZMatrixAtom(data, element, mmp::SuggestAtom(frame, element, picked));
}

void TestBuilding() {
	MoleculeData data(nullptr);
	for (const auto & [element, bonded] : std::vector<std::pair<int, long>>{
			 {6, 0}, {6, 0}, {8, 1}, {1, 2}, {1, 1}, {1, 1}, {1, 0}, {1, 0}, {1, 0}}) {
		const std::vector<CPoint3D> before = Places(data);
		Grow(data, element, {bonded});
		Check(Moved(before, Places(data), before.size()) == 0.0f,
			  "adding atom " + std::to_string(before.size() + 1) + " moves nothing");
		if (before.size() == 6) // C C O H H H: the first carbon still misses its three
			Check(mmp::AtomToAddTo(*data.GetCurrentFramePtr()) == 0,
				  "the next atom goes to one with room for a bond");
	}
	const Frame & frame = *data.GetCurrentFramePtr();
	Check(frame.GetNumAtoms() == 9 && frame.GetNumBonds() == 8, "ethanol, atom by atom");
	Check(mmp::AtomToAddTo(frame) == 8, "with all bonds made, it goes to the last atom");
	const std::vector<CPoint3D> places = Places(data);
	float closest = 10.0f;
	for (std::size_t i = 0; i < places.size(); i++)
		for (std::size_t j = 0; j < i; j++)
			closest = std::min(closest, (places[i] - places[j]).Magnitude());
	Check(closest > 0.9f, "no two atoms are on top of each other");
	for (long atom : {0L, 1L}) {
		int hydrogens = 0;
		float angles = 0.0f;
		for (long a = 0; a < 9; a++) {
			for (long b = 0; b < a; b++) {
				float angle = 0.0f;
				if (frame.BondExists(a, atom) < 0 || frame.BondExists(b, atom) < 0) continue;
				Check(data.GetCurrentFramePtr()->GetBondAngle(a, atom, b, &angle),
					  "an angle at a carbon");
				angles = std::max(angles, std::fabs(angle - 109.47f));
				hydrogens++;
			}
		}
		Check(hydrogens == 6 && angles < 1.0f,
			  "carbon " + std::to_string(atom + 1) + " is tetrahedral");
	}
	const mmp::ZMatrixEntry picked = mmp::SuggestAtom(frame, 1, {4, 1, 0});
	Check(picked.references == std::array<long, 3>{4, 1, 0},
		  "three picked atoms are used in order");
	const mmp::ZMatrixEntry odd = mmp::SuggestAtom(frame, 1, {2, 2, 99, -1});
	Check(odd.references == std::array<long, 3>{2, 1, 3} ||
			  odd.references == std::array<long, 3>{2, 1, 0},
		  "picks that are repeated or no atoms are left out");

	const auto refused = [&data](std::array<long, 3> references) {
		mmp::ZMatrixEntry entry;
		entry.references = references;
		entry.values = {1.0, 109.0, 0.0};
		try {
			mmp::AddZMatrixAtom(data, 1, entry);
		} catch (const std::invalid_argument &) {
			return data.GetCurrentFramePtr()->GetNumAtoms() == 9;
		}
		return false;
	};
	Check(refused({0, 0, 1}) && refused({0, 1, -1}) && refused({0, 1, 9}),
		  "an atom with wrong references is not added");
}

/// A new atom goes along a triple bond and into the plane of a double one.
void TestHybridization() {
	const std::unique_ptr<MoleculeData> alkyne = Read("C\nC 1 1.2\n");
	Frame & frame = *alkyne->GetCurrentFramePtr();
	frame.GetBond(0).Order = BondOrder::kTripleBond;
	Grow(*alkyne, 1, {0});
	float angle = 0.0f;
	Check(frame.GetBondAngle(2, 0, 1, &angle) && angle > 179.0f, "a triple bond is linear");
	const std::unique_ptr<MoleculeData> alkene = Read("C\nC 1 1.33\n");
	Frame & plane = *alkene->GetCurrentFramePtr();
	plane.GetBond(0).Order = BondOrder::kDoubleBond;
	for (long carbon : {0L, 0L, 1L, 1L}) Grow(*alkene, 1, {carbon});
	const std::vector<CPoint3D> places = Places(*alkene);
	CPoint3D normal;
	const CPoint3D bond = places[1] - places[0], hydrogen = places[2] - places[0];
	CrossProduct3D(&bond, &hydrogen, &normal);
	float height = 0.0f;
	for (const CPoint3D & place : places) {
		const CPoint3D offset = place - places[0];
		height = std::max(height, std::fabs(DotProduct3D(&offset, &normal)));
	}
	Check(height < 1.0e-3f, "ethylene is flat");
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2 || !LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml>\n", argv[0]);
		return 2;
	}
	TestText();
	TestApply();
	TestReferences();
	TestLinear();
	TestBuilding();
	TestHybridization();
	std::printf("%d failure(s)\n", gFailures);
	return gFailures ? 1 : 0;
}
