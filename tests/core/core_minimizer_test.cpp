/*
 * MinimizeEnergy (EnergyMinimizer.h) with the Universal Force Field: the shapes
 * that distorted, flat and collapsed structures relax to, and how it ends. Then
 * the clean-up of a frame (GeometryCleanup.h) and the frames it is not for.
 */

#include "EnergyMinimizer.h"
#include "Frame.h"
#include "GeometryCleanup.h"
#include "UniversalForceField.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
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

using Coordinates = std::vector<double>;

struct Molecule {
	std::vector<int> elements;
	Coordinates coordinates;
	std::vector<std::vector<long>> bonds; ///< pairs, all of them single
};

mmp::UniversalForceField ForceFieldOf(const Molecule & molecule) {
	::Frame frame(nullptr);
	const Coordinates & x = molecule.coordinates;
	for (std::size_t i = 0; i < molecule.elements.size(); i++)
		frame.AddAtom(molecule.elements[i],
					  CPoint3D(static_cast<float>(x[3 * i]), static_cast<float>(x[3 * i + 1]),
							   static_cast<float>(x[3 * i + 2])));
	for (const std::vector<long> & bond : molecule.bonds) frame.AddBond(bond[0], bond[1]);
	return mmp::UniversalForceField(frame);
}

/// Also checks what holds for every minimization that is left to finish.
Coordinates Relaxed(const Molecule & molecule) {
	const mmp::UniversalForceField field = ForceFieldOf(molecule);
	const mmp::Minimization result = mmp::MinimizeEnergy(field, molecule.coordinates);
	CHECK(result.outcome == mmp::MinimizerOutcome::Converged);
	CHECK(result.steps > 0);
	CHECK(result.startEnergy == field.Evaluate(molecule.coordinates).energy.Total());
	CHECK(result.energy < result.startEnergy);
	const auto end = field.Evaluate(result.coordinates);
	CHECK(result.energy == end.energy.Total());
	for (double component : end.gradient)
		CHECK(std::fabs(component) <= mmp::MinimizerOptions().gradientTolerance);
	return result.coordinates;
}

double Distance(const Coordinates & x, std::size_t a, std::size_t b) {
	double sum = 0.0;
	for (std::size_t c = 0; c < 3; c++)
		sum += (x[3 * a + c] - x[3 * b + c]) * (x[3 * a + c] - x[3 * b + c]);
	return std::sqrt(sum);
}

/// a-vertex-b in degrees.
double Angle(const Coordinates & x, std::size_t a, std::size_t vertex, std::size_t b) {
	const double p = Distance(x, a, vertex), q = Distance(x, b, vertex), r = Distance(x, a, b);
	return std::acos(std::clamp((p * p + q * q - r * r) / (2.0 * p * q), -1.0, 1.0)) * 180.0 /
		   std::acos(-1.0);
}

bool Near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

/// The angles at atom 0 between all pairs of the other atoms, ascending.
std::vector<double> AnglesAtFirst(const Coordinates & x) {
	std::vector<double> angles;
	for (std::size_t a = 1; a < x.size() / 3; a++)
		for (std::size_t b = a + 1; b < x.size() / 3; b++) angles.push_back(Angle(x, a, 0, b));
	std::sort(angles.begin(), angles.end());
	return angles;
}

/// A six-membered ring of carbons in the plane with the hydrogens each has.
Molecule Ring(int hydrogens) {
	Molecule molecule;
	const double turn = std::acos(-1.0) / 3.0;
	for (long i = 0; i < 6; i++) {
		molecule.elements.push_back(6);
		molecule.coordinates.insert(molecule.coordinates.end(),
									{1.45 * std::cos(i * turn), 1.45 * std::sin(i * turn), 0.0});
		molecule.bonds.push_back({i, (i + 1) % 6});
	}
	for (long i = 0; i < 6; i++)
		for (int h = 0; h < hydrogens; h++) {
			molecule.bonds.push_back({i, static_cast<long>(molecule.elements.size())});
			molecule.elements.push_back(1);
			const double height = hydrogens == 1 ? 0.0 : (h == 0 ? 0.9 : -0.9);
			molecule.coordinates.insert(
				molecule.coordinates.end(),
				{2.1 * std::cos(i * turn), 2.1 * std::sin(i * turn), height});
		}
	return molecule;
}

void TestBenzene() {
	Molecule benzene = Ring(1);
	for (std::size_t i = 0; i < benzene.coordinates.size(); i++)
		benzene.coordinates[i] += 0.08 * std::sin(static_cast<double>(7 * i * i + 1));
	const Coordinates x = Relaxed(benzene);
	for (std::size_t i = 0; i < 6; i++) {
		CHECK(Near(Distance(x, i, (i + 1) % 6), 1.40, 0.01));
		CHECK(Near(Distance(x, i, i + 6), 1.08, 0.01));
		CHECK(Near(Angle(x, i, (i + 1) % 6, (i + 2) % 6), 120.0, 0.2));
		// Opposite atoms are two bonds apart only in a flat ring.
		CHECK(Near(Distance(x, i, (i + 3) % 6), 2.0 * Distance(x, i, (i + 1) % 6), 0.01));
	}
}

/// Structures whose forces cancel although they are no minimum.
void TestFlat() {
	const Coordinates methane =
		Relaxed({{6, 1, 1, 1, 1},
				 {0.0, 0.0, 0.0, 1.1, 0.0, 0.0, -1.1, 0.0, 0.0, 0.0, 1.1, 0.0, 0.0, -1.1, 0.0},
				 {{0, 1}, {0, 2}, {0, 3}, {0, 4}}});
	for (double angle : AnglesAtFirst(methane)) CHECK(Near(angle, 109.47, 0.2));

	const Coordinates cyclohexane = Relaxed(Ring(2));
	for (std::size_t i = 0; i < 6; i++) {
		CHECK(Near(Distance(cyclohexane, i, (i + 1) % 6), 1.53, 0.02));
		CHECK(Angle(cyclohexane, i, (i + 1) % 6, (i + 2) % 6) < 114.0);
	}
}

void TestCollapsed() {
	// All hydrogens in one place
	const Coordinates methane =
		Relaxed({{6, 1, 1, 1, 1},
				 {0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.5, 0.0, 0.0, 0.5, 0.0, 0.0, 0.5, 0.0, 0.0},
				 {{0, 1}, {0, 2}, {0, 3}, {0, 4}}});
	for (double angle : AnglesAtFirst(methane)) CHECK(Near(angle, 109.47, 0.2));
	CHECK(Near(Distance(methane, 0, 1), 1.11, 0.01));

	const Coordinates neon = Relaxed({{10, 10}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {}});
	CHECK(Distance(neon, 0, 1) > 3.0);
}

/// Five bonds, which have no natural angles, still give the bipyramid.
void TestBipyramid() {
	const std::vector<double> angles =
		AnglesAtFirst(Relaxed({{15, 9, 9, 9, 9, 9},
							   {0.0, 0.0, 0.0, 1.5, 0.2, 0.0, -1.0, 1.0, 0.3, -0.5, -1.4, 0.0, 0.2,
								0.0, 1.6, 0.0, 0.3, -1.5},
							   {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {0, 5}}}));
	CHECK(angles.size() == 10);
	for (std::size_t i = 0; i < angles.size(); i++)
		CHECK(Near(angles[i], i < 6 ? 90.0 : (i < 9 ? 120.0 : 180.0), 1.0));
}

void TestRepeatable() {
	const Molecule molecule = Ring(2);
	const mmp::UniversalForceField field = ForceFieldOf(molecule);
	const mmp::Minimization first = mmp::MinimizeEnergy(field, molecule.coordinates);
	const mmp::Minimization second = mmp::MinimizeEnergy(field, molecule.coordinates);
	CHECK(first.coordinates == second.coordinates && first.steps == second.steps);
	// What has been relaxed stays exactly where it is.
	const mmp::Minimization again = mmp::MinimizeEnergy(field, first.coordinates);
	CHECK(again.outcome == mmp::MinimizerOutcome::Converged);
	CHECK(again.coordinates == first.coordinates);
	CHECK(again.energy == again.startEnergy);
}

void TestEnding() {
	const Molecule molecule = Ring(2);
	const mmp::UniversalForceField field = ForceFieldOf(molecule);

	mmp::MinimizerOptions options;
	options.maxSteps = 3;
	mmp::Minimization result = mmp::MinimizeEnergy(field, molecule.coordinates, options);
	CHECK(result.outcome == mmp::MinimizerOutcome::StepLimit);
	CHECK(result.steps == 3 && result.energy < result.startEnergy);

	options.maxSteps = 0;
	result = mmp::MinimizeEnergy(field, molecule.coordinates, options);
	CHECK(result.outcome == mmp::MinimizerOutcome::StepLimit);
	CHECK(result.coordinates == molecule.coordinates && result.energy == result.startEnergy);

	// Until the first minimum the energy falls at every step; cancelling keeps the last one.
	options = mmp::MinimizerOptions();
	std::vector<double> energies;
	options.proceed = [&energies](int step, double energy) {
		CHECK(step == static_cast<int>(energies.size()));
		energies.push_back(energy);
		return step < 5;
	};
	result = mmp::MinimizeEnergy(field, molecule.coordinates, options);
	CHECK(result.outcome == mmp::MinimizerOutcome::Cancelled);
	CHECK(result.steps == 5 && energies.size() == 6);
	CHECK(energies.front() == result.startEnergy && energies.back() == result.energy);
	for (std::size_t i = 1; i < energies.size(); i++) CHECK(energies[i] < energies[i - 1]);
}

void TestRefused() {
	const Molecule molecule = Ring(1);
	const mmp::UniversalForceField field = ForceFieldOf(molecule);
	const auto refused = [&field](const Coordinates & x, double tolerance) {
		mmp::MinimizerOptions options;
		options.gradientTolerance = tolerance;
		try {
			mmp::MinimizeEnergy(field, x, options);
		} catch (const std::invalid_argument &) {
			return true;
		}
		return false;
	};
	CHECK(refused(molecule.coordinates, 0.0));
	CHECK(refused(molecule.coordinates, std::numeric_limits<double>::quiet_NaN()));
	CHECK(refused(Coordinates(35), 0.05));
	Coordinates broken = molecule.coordinates;
	broken[4] = std::numeric_limits<double>::infinity();
	CHECK(refused(broken, 0.05));

	const mmp::Minimization nothing = mmp::MinimizeEnergy(ForceFieldOf({}), {});
	CHECK(nothing.outcome == mmp::MinimizerOutcome::Converged && nothing.steps == 0);
}

void AddWater(::Frame & frame) {
	frame.AddAtom(8, CPoint3D(0.0f, 0.0f, 0.0f));
	frame.AddAtom(1, CPoint3D(1.3f, 0.0f, 0.0f));
	frame.AddAtom(1, CPoint3D(0.0f, 1.2f, 0.0f));
	frame.AddBond(0, 1);
	frame.AddBond(0, 2);
}

void TestFrame() {
	::Frame frame(nullptr);
	CHECK(!mmp::CanCleanUpGeometry(frame));
	AddWater(frame);
	CHECK(mmp::CanCleanUpGeometry(frame));

	const mmp::Minimization result = mmp::CleanUpGeometry(frame);
	CHECK(result.outcome == mmp::MinimizerOutcome::Converged);
	CHECK(frame.GetAtom(1).Position.x == 1.3f); // only read so far
	mmp::SetCoordinates(frame, result.coordinates);
	CHECK(frame.GetNumAtoms() == 3 && frame.GetNumBonds() == 2);
	for (long bond : {0, 1}) CHECK(Near(frame.GetBondLength(bond), 0.99, 0.01));
	float angle = 0.0f;
	CHECK(frame.GetBondAngle(1, 0, 2, &angle) && Near(angle, 104.5, 0.2));

	bool thrown = false;
	try {
		mmp::SetCoordinates(frame, Coordinates(6));
	} catch (const std::invalid_argument &) {
		thrown = true;
	}
	CHECK(thrown);
}

/// Each of these makes a frame that could be cleaned up one that cannot.
void TestFramesLeftAlone() {
	void (*const changes[])(::Frame &) = {
		[](::Frame & frame) { frame.AddOrbitalSet(std::make_unique<OrbitalRec>()); },
		[](::Frame & frame) { frame.SetRMSGradient(0.1f); },
		[](::Frame & frame) {
			mmp::SpectrumData data;
			data.states.emplace_back();
			CHECK(frame.SetSpectrumData(data));
		},
		[](::Frame & frame) { frame.GetAtom(1).IsEffectiveFragment(true); },
		[](::Frame & frame) { frame.GetAtom(1).IsSIMOMMAtom(true); }};
	for (const auto change : changes) {
		::Frame frame(nullptr);
		AddWater(frame);
		CHECK(mmp::CanCleanUpGeometry(frame));
		change(frame);
		CHECK(!mmp::CanCleanUpGeometry(frame));
	}
}

} // namespace

int main() {
	TestBenzene();
	TestFlat();
	TestCollapsed();
	TestBipyramid();
	TestRepeatable();
	TestEnding();
	TestRefused();
	TestFrame();
	TestFramesLeftAlone();
	std::printf("%s\n", failures ? "minimizer tests failed" : "minimizer tests passed");
	return failures ? 1 : 0;
}
