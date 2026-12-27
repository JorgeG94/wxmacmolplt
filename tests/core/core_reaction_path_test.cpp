/*
 * The path from a reactant to a product (ReactionPath.h): laying structures on each
 * other, finding which atom is which, the bonds that change and the structures between.
 *
 * Usage: core_reaction_path_test <MacMolPlt.Prefs.xml>
 */

#include "Frame.h"
#include "Math3D.h"
#include "MoleculeData.h"
#include "ReactionPath.h"
#include "TestPrefs.h"
#include "ZMatrix.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// Vinyl alcohol, then acetaldehyde with its atoms in the same order: the hydrogen of the
/// oxygen (6) goes to the far carbon (1).
const char * const kEnol = "C\n"
						   "C 1 1.335\n"
						   "O 2 1.365 1 127.0\n"
						   "H 2 1.080 1 122.0 3 180.0\n"
						   "H 1 1.080 2 120.0 3 180.0\n"
						   "H 3 0.960 2 108.5 1 0.0\n"
						   "H 1 1.080 2 122.0 3 0.0\n";
const char * const kAldehyde = "C\n"
							   "C 1 1.500\n"
							   "O 2 1.210 1 124.0\n"
							   "H 2 1.110 1 115.0 3 180.0\n"
							   "H 1 1.090 2 110.0 3 120.0\n"
							   "H 1 1.090 2 110.0 3 0.0\n"
							   "H 1 1.090 2 110.0 3 -120.0\n";
/// Two methyl groups on one carbon, and an ethyl on it.
const char * const kIsopentane = "C\n"
								 "C 1 1.53\n"
								 "C 2 1.53 1 111.0\n"
								 "C 2 1.53 1 111.0 3 124.0\n"
								 "C 4 1.53 2 114.0 1 60.0\n"
								 "H 2 1.10 1 108.0 3 -118.0\n"
								 "H 1 1.09 2 111.0 3 60.0\n"
								 "H 1 1.09 2 111.0 3 180.0\n"
								 "H 1 1.09 2 111.0 3 -60.0\n"
								 "H 3 1.09 2 111.0 1 60.0\n"
								 "H 3 1.09 2 111.0 1 180.0\n"
								 "H 3 1.09 2 111.0 1 -60.0\n"
								 "H 4 1.10 2 109.0 5 122.0\n"
								 "H 4 1.10 2 109.0 5 -122.0\n"
								 "H 5 1.09 4 111.0 2 60.0\n"
								 "H 5 1.09 4 111.0 2 180.0\n"
								 "H 5 1.09 4 111.0 2 -60.0\n";

std::unique_ptr<MoleculeData> Read(const std::string & text) {
	return mmp::ReadZMatrixText(text, *gPreferences);
}

std::vector<CPoint3D> Places(const Frame & frame) {
	std::vector<CPoint3D> places;
	for (const mpAtom & atom : frame.GetAtoms()) places.push_back(atom.Position);
	return places;
}

std::vector<CPoint3D> Moved(const std::vector<CPoint3D> & points, const Matrix4D transform) {
	std::vector<CPoint3D> moved(points.size());
	for (std::size_t i = 0; i < points.size(); i++) Rotate3DPt(transform, points[i], &moved[i]);
	return moved;
}

/// The farthest any point is from its partner.
double Farthest(const std::vector<CPoint3D> & a, const std::vector<CPoint3D> & b) {
	double farthest = a.size() == b.size() ? 0.0 : 1.0e9;
	for (std::size_t i = 0; i < std::min(a.size(), b.size()); i++)
		farthest = std::max(farthest, static_cast<double>((a[i] - b[i]).Magnitude()));
	return farthest;
}

void Turn(Frame & frame) {
	Matrix4D turn;
	RotateAroundAxis(turn, CPoint3D(0.36f, -0.48f, 0.8f), 137.0f);
	const std::vector<CPoint3D> turned = Moved(Places(frame), turn);
	for (std::size_t i = 0; i < turned.size(); i++)
		frame.SetAtomPosition(static_cast<long>(i), turned[i] + CPoint3D(3.0f, -2.0f, 7.0f));
}

/// An order that leaves no atom where it was.
std::vector<long> Scrambled(long atoms) {
	std::vector<long> order;
	for (long i = 0; i < atoms; i++) order.push_back((5 * i + 3) % atoms);
	return order;
}

double Distance(const std::vector<double> & x, std::size_t a, std::size_t b) {
	return std::hypot(x[3 * a] - x[3 * b], x[3 * a + 1] - x[3 * b + 1],
					  x[3 * a + 2] - x[3 * b + 2]);
}

bool Refused(const std::function<void()> & call) {
	try {
		call();
	} catch (const std::invalid_argument &) {
		return true;
	}
	return false;
}

void TestSuperposition() {
	const auto molecule = Read(kIsopentane);
	Frame & frame = *molecule->GetCurrentFramePtr();
	const std::vector<CPoint3D> places = Places(frame);
	Turn(frame);
	Matrix4D transform;
	mmp::Superposition(Places(frame), places, transform);
	Check(Farthest(Moved(Places(frame), transform), places) < 1.0e-4,
		  "a turned and shifted molecule is laid on itself");

	std::vector<CPoint3D> mirrored = places;
	for (CPoint3D & place : mirrored) place.x = -place.x;
	mmp::Superposition(mirrored, places, transform);
	Check(std::fabs(DeterminantMatrix(transform) - 1.0f) < 1.0e-4f,
		  "a mirror image is turned, not reflected");
	Check(Farthest(Moved(mirrored, transform), places) > 0.5, "so it does not fit");

	mmp::Superposition({places[0]}, {places[5]}, transform);
	Check(Farthest(Moved({places[0]}, transform), {places[5]}) < 1.0e-5, "one atom is shifted");
	Check(Refused([&] { mmp::Superposition({}, {}, transform); }), "no atoms are refused");
}

void TestBondChanges() {
	const auto enol = Read(kEnol), aldehyde = Read(kAldehyde);
	const Frame & reactant = *enol->GetCurrentFramePtr();
	const Frame & product = *aldehyde->GetCurrentFramePtr();
	Check(mmp::SameAtoms(reactant, product), "tautomers in the same order have the same atoms");
	const std::vector<mmp::BondChange> changes = mmp::BondChanges(reactant, product);
	Check(changes.size() == 2 && !changes[0].forms && changes[0].atom1 == 2 &&
			  changes[0].atom2 == 5 && changes[1].forms && changes[1].atom1 == 0 &&
			  changes[1].atom2 == 5,
		  "the hydrogen leaves the oxygen for the carbon");
	Check(mmp::BondChanges(reactant, reactant).empty(), "nothing changes from itself to itself");
}

void TestMatching() {
	const auto first = Read(kIsopentane), second = Read(kIsopentane);
	const Frame & reactant = *first->GetCurrentFramePtr();
	Frame & product = *second->GetCurrentFramePtr();
	Turn(product);
	std::optional<std::vector<long>> order = mmp::MatchAtoms(reactant, product);
	bool own = order.has_value();
	for (std::size_t i = 0; own && i < order->size(); i++)
		own = (*order)[i] == static_cast<long>(i);
	Check(own, "an order that fits is kept");

	mmp::ReorderAtoms(product, Scrambled(product.GetNumAtoms()));
	Check(!mmp::SameAtoms(reactant, product), "scrambled atoms are not the same");
	order = mmp::MatchAtoms(reactant, product);
	Check(order.has_value(), "scrambled atoms can be matched");
	if (order) {
		mmp::ReorderAtoms(product, *order);
		Check(mmp::SameAtoms(reactant, product) && mmp::BondChanges(reactant, product).empty(),
			  "matched atoms have the same bonds");
		Matrix4D transform;
		mmp::Superposition(Places(product), Places(reactant), transform);
		Check(Farthest(Moved(Places(product), transform), Places(reactant)) < 1.0e-3,
			  "alike methyl groups and hydrogens are matched by where they are");
	}

	const auto enol = Read(kEnol), aldehyde = Read(kAldehyde);
	Frame & keto = *aldehyde->GetCurrentFramePtr();
	mmp::ReorderAtoms(keto, Scrambled(keto.GetNumAtoms()));
	Turn(keto);
	order = mmp::MatchAtoms(*enol->GetCurrentFramePtr(), keto);
	if (order) mmp::ReorderAtoms(keto, *order);
	const std::vector<mmp::BondChange> changes =
		order ? mmp::BondChanges(*enol->GetCurrentFramePtr(), keto)
			  : std::vector<mmp::BondChange>();
	Check(changes.size() == 2 && changes[0].atom1 == 2 && changes[0].atom2 == 5 &&
			  changes[1].atom1 == 0 && changes[1].atom2 == 5,
		  "a scrambled product is matched with the fewest bonds changed");

	Check(!mmp::MatchAtoms(reactant, keto), "other molecules cannot be matched");
	Check(Refused([&] { mmp::ReorderAtoms(keto, {0, 1, 2, 3, 4, 5, 5}); }),
		  "an order that repeats an atom is refused");
}

void TestInterpolation() {
	const std::vector<double> hcn = {0.0, 0.0, 0.0, 1.16, 0.0, 0.0, -1.07, 0.0, 0.0};
	const std::vector<double> hnc = {0.0, 0.0, 0.0, 1.16, 0.0, 0.0, 2.16, 0.0, 0.0};
	const auto nearest = [](const std::vector<std::vector<double>> & path) {
		double distance = 1.0e9;
		for (const std::vector<double> & x : path)
			distance = std::min({distance, Distance(x, 0, 2), Distance(x, 1, 2)});
		return distance;
	};
	const auto line = mmp::InterpolatePath(hcn, hnc, 9, mmp::PathKind::StraightLine);
	Check(line.size() == 9, "as many structures as points");
	Check(line.size() == 9 && std::fabs(line[4][6] - 0.545) < 1.0e-9,
		  "the middle of a straight line is half way");
	Check(nearest(line) < 0.3, "on a straight line the hydrogen of HCN runs into the carbon");
	const auto around = mmp::InterpolatePath(hcn, hnc, 9, mmp::PathKind::Distances);
	std::printf("      nearest %.3f\n", nearest(around));
	Check(nearest(around) > 0.95, "with distances it goes around");
	bool even = true;
	std::vector<double> before = hcn;
	for (const std::vector<double> & x : around) {
		even = even && std::hypot(x[6] - before[6], x[7] - before[7], x[8] - before[8]) < 0.8;
		before = x;
	}
	Check(even && std::hypot(hnc[6] - before[6], hnc[7] - before[7], hnc[8] - before[8]) < 0.8,
		  "without a jump");
	Check(around == mmp::InterpolatePath(hcn, hnc, 9, mmp::PathKind::Distances),
		  "the same input gives the same path");

	const auto still = mmp::InterpolatePath(hcn, hcn, 3, mmp::PathKind::Distances);
	bool same = still.size() == 3;
	for (const std::vector<double> & x : still)
		for (std::size_t i = 0; i < x.size(); i++) same = same && std::fabs(x[i] - hcn[i]) < 1.0e-4;
	Check(same, "a structure stays put on the way to itself");
	Check(Refused([&] { mmp::InterpolatePath(hcn, {0.0}, 3, mmp::PathKind::Distances); }) &&
			  Refused([&] { mmp::InterpolatePath(hcn, hnc, 0, mmp::PathKind::Distances); }),
		  "different structures and no points are refused");
}

void TestInsertPath() {
	const auto molecule = Read(kEnol), aldehyde = Read(kAldehyde);
	Turn(*aldehyde->GetCurrentFramePtr());
	const Frame & keto = *aldehyde->GetCurrentFramePtr();
	Check(Refused(
			  [&] { mmp::InsertPath(*molecule, 0, 5, mmp::PathKind::Distances, *gPreferences); }) &&
			  molecule->GetNumFrames() == 1,
		  "a path without a product is refused");
	Frame * const product = molecule->AddFrame(keto.GetNumAtoms(), keto.GetNumBonds());
	product->RestoreAtomsAndBonds(keto.GetAtoms(), keto.GetBonds(), {}, {});

	const Frame * const reactant = molecule->GetFrame(0);
	const std::vector<CPoint3D> start = Places(*reactant);
	const auto frames = mmp::InsertPath(*molecule, 0, 7, mmp::PathKind::Distances, *gPreferences);
	Check(frames.size() == 7 && molecule->GetNumFrames() == 9, "seven frames are added");
	bool between = molecule->GetFrame(0) == reactant && molecule->GetFrame(8) == product;
	for (std::size_t i = 0; i < frames.size(); i++)
		between = between && molecule->GetFrame(static_cast<long>(i) + 1) == frames[i];
	Check(between, "between the reactant and the product, in order");
	Check(molecule->GetCurrentFramePtr() == frames[3], "the middle one is shown");
	Check(Farthest(Places(*reactant), start) == 0.0, "the reactant is not moved");

	bool smooth = true, whole = true;
	for (long i = 1; i < molecule->GetNumFrames(); i++) {
		smooth = smooth &&
				 Farthest(Places(*molecule->GetFrame(i - 1)), Places(*molecule->GetFrame(i))) < 0.6;
		float bond = 0.0f;
		whole = whole && molecule->GetFrame(i)->GetBondLength(0, 1, &bond) && bond > 1.3f &&
				bond < 1.52f;
	}
	Check(smooth, "the product was turned onto the reactant and no atom jumps");
	Check(whole, "the carbon-carbon bond goes from double to single");
	float leaving = 0.0f, arriving = 0.0f;
	molecule->GetCurrentFramePtr()->GetBondLength(2, 5, &leaving);
	molecule->GetCurrentFramePtr()->GetBondLength(0, 5, &arriving);
	std::printf("      O-H %.3f, C-H %.3f\n", leaving, arriving);
	Check(leaving > 1.2f && leaving < 2.0f && arriving > 1.2f && arriving < 2.0f,
		  "half way the hydrogen is between the oxygen and the carbon");
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2 || !LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "usage: core_reaction_path_test <MacMolPlt.Prefs.xml>\n");
		return 2;
	}
	TestSuperposition();
	TestBondChanges();
	TestMatching();
	TestInterpolation();
	TestInsertPath();
	std::printf("%d failures\n", gFailures);
	return gFailures ? 1 : 0;
}
