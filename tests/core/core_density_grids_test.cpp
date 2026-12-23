/*
 * Checks the 1D and 2D grids that build their orbital occupations and AO
 * amplitude vectors themselves: the total density (RHF, ROHF and UHF
 * occupations), a plotted orbital and a plotted AO, against a direct
 * evaluation at each grid point.
 *
 * Usage: core_density_grids_test <MacMolPlt.Prefs.xml> <input with orbitals>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MyTypes.h"
#include "MoleculeData.h"
#include "BasisSet.h"
#include "Prefs.h"
#include "Progress.h"
#include "SurfaceTypes.h"
#include "OrbitalsInternal.h"
#include "TestPrefs.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// Reaches the orbitals of a frame and the grids of the surfaces.
class CoreAccess {
public:
	static const std::vector<std::unique_ptr<OrbitalRec>> & Orbitals(const Frame & frame) {
		return frame.Orbs;
	}
	static mpAtom * Atoms(Frame & frame) {return frame.Atoms.data();}
};
class SceneBuilderTestAccess {
public:
	static const std::vector<float> & Grid(const Surf2DBase & s) {return s.Grid;}
	static const std::vector<float> & Grid(const Surf1DBase & s) {return s.Grid;}
	static void SetLine(Surf1DBase & s, const CPoint3D & start, const CPoint3D & end) {
		s.Start = start;
		s.End = end;
	}
};

namespace {

const long kPoints = 5;

struct Setup {
	MoleculeData data;
	Frame * frame;
	BasisSet * basis;
	OrbitalRec * orbs;
	long numFunctions;
	Setup() : data(NULL), frame(NULL), basis(NULL), orbs(NULL), numFunctions(0) {}
};

bool Load(Setup & s, const char * input) {
	Progress progress;
	FileReader reader(&s.data, gPreferences, &progress);
	if (reader.ReadFile(std::string(input)) <= 0) return false;
	s.frame = s.data.GetCurrentFramePtr();
	s.basis = s.data.GetBasisSet();
	if (!s.basis || CoreAccess::Orbitals(*s.frame).empty()) return false;
	s.orbs = CoreAccess::Orbitals(*s.frame)[0].get();
	s.numFunctions = s.basis->GetNumBasisFuncs(false);
	return s.orbs && !s.orbs->Vectors.empty();
}

/// sum over orbitals of occupation * (the orbital's amplitude)^2 at a point (Bohr).
double Density(Setup & s, const std::vector<float> & occA, const std::vector<float> & occB,
			   const std::vector<float> & vectorsB, float x, float y, float z) {
	std::vector<float> ao(static_cast<size_t>(s.numFunctions));
	CalculateAOAmplitudeVector(x, y, z, CoreAccess::Atoms(*s.frame), s.basis, ao.data(), s.frame->GetNumAtoms());
	double sum = 0.0;
	for (size_t m = 0; m < occA.size(); m++) {
		double amp = 0.0;
		for (long i = 0; i < s.numFunctions; i++) amp += s.orbs->Vectors[m * s.numFunctions + i] * ao[i];
		sum += occA[m] * amp * amp;
	}
	for (size_t m = 0; m < occB.size(); m++) {
		double amp = 0.0;
		for (long i = 0; i < s.numFunctions; i++) amp += vectorsB[m * s.numFunctions + i] * ao[i];
		sum += occB[m] * amp * amp;
	}
	return sum;
}

double Mismatch(const std::vector<float> & grid, const std::vector<double> & reference) {
	if (grid.size() != reference.size()) return 1.0e30;
	double worst = 0.0, largest = 0.0;
	for (size_t i = 0; i < grid.size(); i++) {
		worst = std::max(worst, std::fabs(grid[i] - reference[i]));
		largest = std::max(largest, std::fabs(reference[i]));
	}
	return largest > 0.0 ? worst / largest : 1.0e30;	// an all-zero reference proves nothing
}

void Plane(Surf2DBase & surface) {
	CPoint3D origin(-1.0f, -0.8f, 0.3f), xInc(0.5f, 0.0f, 0.0f), yInc(0.0f, 0.4f, 0.1f);
	surface.SetNumGridPoints(kPoints);
	surface.SetOrigin(&origin);
	surface.SetXIncrement(&xInc);
	surface.SetYIncrement(&yInc);
}

/// Reference grid of a 2D surface from f(x, y, z) at the points in Bohr.
template <class F>
std::vector<double> Reference2D(F f) {
	std::vector<double> ref;
	for (long ix = 0; ix < kPoints; ix++)
		for (long iy = 0; iy < kPoints; iy++) {
			const float x = static_cast<float>((-1.0 + 0.5 * ix) * kAng2BohrConversion);
			const float y = static_cast<float>((-0.8 + 0.4 * iy) * kAng2BohrConversion);
			const float z = static_cast<float>((0.3 + 0.1 * iy) * kAng2BohrConversion);
			ref.push_back(f(x, y, z));
		}
	return ref;
}

/// Records what a calculation reports as its progress.
class RecordingProgress : public Progress {
public:
	std::vector<int> percents;
protected:
	bool Report(int percent, const std::string &) override {
		percents.push_back(percent);
		return true;
	}
};

/// The percentages must climb from 0 towards 100; integer division reported 0 for every point.
bool ProgressAdvances(const RecordingProgress & p) {
	if (p.percents.empty()) return false;
	for (size_t i = 1; i < p.percents.size(); i++)
		if (p.percents[i] < p.percents[i - 1]) return false;
	return p.percents.front() == 0 && p.percents.back() >= 50 && p.percents.back() <= 100;
}

void TestProgress(const char * input) {
	Setup s;
	if (!Load(s, input)) {
		Check(false, std::string("read ") + input + " with orbitals");
		return;
	}
	{
		TEDensity2DSurface ted2(gPreferences);
		Plane(ted2);
		ted2.setTargetOrbSet(0);
		RecordingProgress progress;
		ted2.CalculateMOGrid(&s.data, &progress);
		Check(ProgressAdvances(progress), "the 2D total density reports progress from 0 towards 100");
	}
	{
		TEDensity1DSurface ted1(gPreferences);
		ted1.SetNumGridPoints(kPoints * 2);
		SceneBuilderTestAccess::SetLine(ted1, CPoint3D(-1.0f, 0.2f, 0.0f), CPoint3D(0.5f, -0.4f, 0.8f));
		ted1.setTargetOrbSet(0);
		RecordingProgress progress;
		ted1.CalculateMOGrid(&s.data, &progress);
		Check(ProgressAdvances(progress), "the 1D total density reports progress from 0 towards 100");
	}
	{
		Orb2DSurface mo(gPreferences);
		Plane(mo);
		mo.SetTargetSet(0);
		mo.SetTargetOrb(1);
		RecordingProgress progress;
		mo.CalculateMOGrid(&s.data, &progress);
		Check(ProgressAdvances(progress), "a plotted orbital reports progress from 0 towards 100");
	}
}

void TestDensity(const char * input) {
	Setup s;
	if (!Load(s, input)) {
		Check(false, std::string("read ") + input + " with orbitals");
		return;
	}
	const long nOccA = s.orbs->NumOccupiedAlphaOrbs;
	const long nOccB = s.orbs->NumOccupiedBetaOrbs;
	Check(nOccA >= 2 && s.orbs->NumAlphaOrbs >= nOccA, "the first orbital set has occupied orbitals");
	const std::vector<float> noB;

	struct Case {
		const char * name;
		TypeOfWavefunction type;
		std::vector<float> occA, occB;
		long betaOrbs;
	};
	std::vector<Case> cases(3);
	cases[0] = {"RHF", TypeOfWavefunction::RHF,
				std::vector<float>(static_cast<size_t>(nOccA), 2.0f), noB, nOccB};
	cases[1] = {"ROHF", TypeOfWavefunction::ROHF,
				std::vector<float>(static_cast<size_t>(nOccA), 1.0f), noB, nOccA - 1};
	for (long i = 0; i < nOccA - 1; i++) cases[1].occA[static_cast<size_t>(i)] = 2.0f;
	cases[2] = {"UHF", TypeOfWavefunction::UHF,
				std::vector<float>(static_cast<size_t>(nOccA), 1.0f), std::vector<float>(2, 1.0f),
				2};
	const std::vector<float> vectorsB(s.orbs->Vectors.rbegin(), s.orbs->Vectors.rend());	// a different beta set

	for (const Case & c : cases) {
		s.orbs->setOrbitalWavefunctionType(c.type);
		s.orbs->NumOccupiedBetaOrbs = c.betaOrbs;
		if (c.type == TypeOfWavefunction::UHF) {
			s.orbs->VectorsB = vectorsB;
			s.orbs->NumBetaOrbs = s.orbs->NumAlphaOrbs;
		}
		const std::string name = std::string(c.name) + " total density";

		TEDensity2DSurface ted2(gPreferences);
		Plane(ted2);
		ted2.setTargetOrbSet(0);
		Progress progress;
		ted2.CalculateMOGrid(&s.data, &progress);
		const std::vector<double> ref2 = Reference2D([&](float x, float y, float z) {
			return Density(s, c.occA, c.occB, vectorsB, x, y, z);
		});
		const double m2 = Mismatch(SceneBuilderTestAccess::Grid(ted2), ref2);
		Check(m2 < 1.0e-4, name + " 2D grid matches the direct sum (relative error " + std::to_string(m2) + ")");

		TEDensity1DSurface ted1(gPreferences);
		ted1.SetNumGridPoints(kPoints * 2);
		CPoint3D start(-1.0f, 0.2f, 0.0f), end(0.5f, -0.4f, 0.8f);
		SceneBuilderTestAccess::SetLine(ted1, start, end);
		ted1.setTargetOrbSet(0);
		ted1.CalculateMOGrid(&s.data, &progress);
		std::vector<double> ref1;
		for (long i = 0; i < kPoints * 2; i++) {
			const double t = static_cast<double>(i) / static_cast<double>(kPoints * 2);
			ref1.push_back(Density(s, c.occA, c.occB, vectorsB,
				static_cast<float>((start.x + t * (end.x - start.x)) * kAng2BohrConversion),
				static_cast<float>((start.y + t * (end.y - start.y)) * kAng2BohrConversion),
				static_cast<float>((start.z + t * (end.z - start.z)) * kAng2BohrConversion)));
		}
		const double m1 = Mismatch(SceneBuilderTestAccess::Grid(ted1), ref1);
		Check(m1 < 1.0e-4, name + " 1D grid matches the direct sum (relative error " + std::to_string(m1) + ")");
	}
}

void TestPlottedOrbital(const char * input) {
	Setup s;
	if (!Load(s, input)) {
		Check(false, std::string("read ") + input + " with orbitals");
		return;
	}
	const long orbital = 1;
	Orb2DSurface mo(gPreferences);
	Plane(mo);
	mo.SetTargetSet(0);
	mo.SetTargetOrb(orbital);
	Progress progress;
	mo.CalculateMOGrid(&s.data, &progress);
	std::vector<double> ref = Reference2D([&](float x, float y, float z) {
		std::vector<float> ao(static_cast<size_t>(s.numFunctions));
		CalculateAOAmplitudeVector(x, y, z, CoreAccess::Atoms(*s.frame), s.basis, ao.data(), s.frame->GetNumAtoms());
		double amp = 0.0;
		for (long i = 0; i < s.numFunctions; i++) amp += s.orbs->Vectors[orbital * s.numFunctions + i] * ao[i];
		return amp;
	});
	const double mMO = Mismatch(SceneBuilderTestAccess::Grid(mo), ref);
	Check(mMO < 1.0e-4, "a plotted MO matches the direct sum (relative error " + std::to_string(mMO) + ")");

	// Plotting each AO is the amplitude of that AO; the last valid one and
	// the first invalid one (PlotOrb == the number of functions) are the edges.
	for (long ao = 0; ao <= s.numFunctions; ao += s.numFunctions) {
		Orb2DSurface aoPlot(gPreferences);
		Plane(aoPlot);
		aoPlot.UseAOs(true);
		aoPlot.SetTargetOrb(ao == 0 ? s.numFunctions - 1 : ao);
		aoPlot.CalculateMOGrid(&s.data, &progress);
		const std::string name = "AO " + std::to_string(aoPlot.GetTargetOrb());
		if (ao == 0) {
			ref = Reference2D([&](float x, float y, float z) {
				std::vector<float> v(static_cast<size_t>(s.numFunctions));
				CalculateAOAmplitudeVector(x, y, z, CoreAccess::Atoms(*s.frame), s.basis, v.data(), s.frame->GetNumAtoms());
				return static_cast<double>(v[static_cast<size_t>(s.numFunctions - 1)]);
			});
			const double m = Mismatch(SceneBuilderTestAccess::Grid(aoPlot), ref);
			Check(m < 1.0e-4, "the last " + name + " matches its amplitude (relative error " + std::to_string(m) + ")");
		} else {
			Check(!aoPlot.HasGrid(), "AO number " + std::to_string(ao) + " does not exist: no grid, no write past the array");
		}
	}
}

}	// namespace

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <input with orbitals>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "unable to load preferences\n");
		return 2;
	}
	TestDensity(argv[2]);
	TestPlottedOrbital(argv[2]);
	TestProgress(argv[2]);
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
