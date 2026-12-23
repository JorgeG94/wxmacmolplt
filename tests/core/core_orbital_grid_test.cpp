/*
 * Checks the streamlined 3D orbital grid (SetupMOScreens plus
 * Orb3DSurface::CalculateGridStreamlined) against CalculateMOAmplitude, the
 * plain evaluation at one point, on a synthetic basis, so that the shells and
 * atoms the screening removes are exactly known.
 *
 * Usage: core_orbital_grid_test <MacMolPlt.Prefs.xml> <input with orbitals>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "GaussHermite.h"
#include "Math3D.h"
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
#include <cstdlib>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

const long kPoints = 7;
const float kOrigin = -3.0f;	// Bohr
const float kIncrement = 1.0f;	// Bohr

/// Friend of Surf3DBase: reaches the grid storage.
class CoreAccess {
public:
	static void Prepare(Orb3DSurface & surface) {
		surface.SetNumXGridPoints(kPoints);
		surface.SetNumYGridPoints(kPoints);
		surface.SetNumZGridPoints(kPoints);
		CPoint3D origin(kOrigin, kOrigin, kOrigin);
		surface.SetOrigin(&origin);
		surface.SetXGridInc(kIncrement);
		surface.SetYGridInc(kIncrement);
		surface.SetZGridInc(kIncrement);
		surface.AllocateGrid(kPoints * kPoints * kPoints);
	}
	static const std::vector<float> & Grid(const Orb3DSurface & surface) {return surface.Grid;}
	static const std::vector<std::unique_ptr<OrbitalRec>> & Orbitals(const Frame & frame) {
		return frame.Orbs;
	}
};

namespace {

/// A basis built by hand: atom i owns the shells shellTypes[i] (base types,
/// the spherical flag is passed to the functions that use the basis).
struct SyntheticBasis {
	BasisSet basis;
	std::vector<mpAtom> atoms;
	long numFunctions;

	SyntheticBasis(const std::vector<std::vector<int> > & shellTypes, const std::vector<CPoint3D> & positions, bool spherical)
		: basis(static_cast<long>(shellTypes.size()), 0), numFunctions(0) {
		atoms.resize(shellTypes.size());
		for (size_t iatom = 0; iatom < shellTypes.size(); iatom++) {
			atoms[iatom].Position = positions[iatom];
			basis.BasisMap[2 * iatom] = static_cast<long>(basis.Shells.size());
			for (int type : shellTypes[iatom]) {
				BasisShell shell;
				shell.ShellType = static_cast<short>(type);
				shell.NumPrims = 2;
				shell.Exponent = {1.3f, 0.4f};
				const float scale = 0.5f + 0.1f * static_cast<float>(basis.Shells.size());
				shell.NormCoef = {0.6f * scale, 0.5f * scale};
				if (type == LShell) shell.NormCoef = {0.6f * scale, 0.5f * scale, 0.3f * scale, 0.2f * scale};
				shell.InputCoef = shell.NormCoef;
				numFunctions += shell.GetNumFuncs(spherical);
				basis.Shells.push_back(shell);
			}
			basis.BasisMap[2 * iatom + 1] = static_cast<long>(basis.Shells.size()) - 1;
		}
		basis.NumShells = static_cast<long>(basis.Shells.size());
		basis.MapLength = static_cast<long>(shellTypes.size());
	}
};

/// A repeatable, non-trivial set of coefficients (never close to zero).
std::vector<float> Coefficients(long count) {
	std::vector<float> v(static_cast<size_t>(count));
	for (long i = 0; i < count; i++)
		v[static_cast<size_t>(i)] = 0.15f + 0.07f * static_cast<float>((i * 7) % 11) * ((i % 3 == 0) ? -1.0f : 1.0f);
	return v;
}

/// Runs the streamlined grid on a synthetic orbital and returns the
/// largest difference from CalculateMOAmplitude at the grid points, relative
/// to the largest amplitude. screenedShells receives the shells screened out.
double StreamlinedMismatch(const SyntheticBasis & sb, const std::vector<float> & mo, bool spherical,
						   long & screenedShells, double & largest) {
	Orb3DSurface surface(gPreferences);
	surface.UseSphericalHarmonics(spherical);
	CoreAccess::Prepare(surface);

	std::vector<int> atomScreen, shellScreen, shellTypes, shellIndex;
	std::vector<CPoint3D> atomList;
	std::vector<short> shellsPerAtom;
	std::vector<float> reducedVector;
	const long numAtoms = static_cast<long>(sb.atoms.size());
	SetupMOScreens(&sb.basis, mo.data(), sb.atoms.data(), atomScreen, shellScreen, numAtoms, atomList,
				   shellsPerAtom, reducedVector, shellTypes, shellIndex, spherical);
	screenedShells = static_cast<long>(std::count_if(shellScreen.begin(), shellScreen.end(), [](int s) {return s != 0;}));

	Progress progress;
	std::atomic<long> percent(0);
	surface.CalculateGridStreamlined(0, kPoints, atomList, &sb.basis, reducedVector, numAtoms, &progress, &percent,
									 &atomScreen, &shellScreen, shellTypes, shellIndex, shellsPerAtom, false);
	const std::vector<float> & grid = CoreAccess::Grid(surface);

	double worst = 0.0;
	largest = 0.0;
	long n = 0;
	for (long ix = 0; ix < kPoints; ix++)
		for (long iy = 0; iy < kPoints; iy++)
			for (long iz = 0; iz < kPoints; iz++) {
				const float reference = CalculateMOAmplitude(kOrigin + ix * kIncrement, kOrigin + iy * kIncrement,
					kOrigin + iz * kIncrement, sb.atoms.data(), &sb.basis, mo.data(), numAtoms, spherical);
				worst = std::max(worst, static_cast<double>(std::fabs(grid[static_cast<size_t>(n)] - reference)));
				largest = std::max(largest, static_cast<double>(std::fabs(reference)));
				n++;
			}
	return worst / (largest > 0.0 ? largest : 1.0);
}

/// Every shell type, nothing screened out: the kernels of the streamlined
/// grid must give what CalculateMOAmplitude gives.
void TestEveryShellType() {
	const std::vector<CPoint3D> positions = {CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(0.6f, 0.2f, -0.3f)};
	const int types[] = {LShell, SShell, PShell, DShell, FShell, GShell, HShell, IShell};
	for (bool spherical : {false, true}) {
		for (int type : types) {
			if (spherical && type == LShell) continue;	// the L shell is not spherical
			const std::vector<std::vector<int> > shells = {{SShell, type}, {PShell, type}};
			SyntheticBasis sb(shells, positions, spherical);
			const std::vector<float> mo = Coefficients(sb.numFunctions);
			long screened = 0;
			double largest = 0.0;
			const double mismatch = StreamlinedMismatch(sb, mo, spherical, screened, largest);
			const std::string name = std::string(spherical ? "spherical" : "cartesian") + " shell type " + std::to_string(type);
			Check(screened == 0 && largest > 0.0, name + ": nothing screened out, orbital not zero");
			Check(mismatch < 1.0e-4, name + ": streamlined grid matches CalculateMOAmplitude (relative error "
				  + std::to_string(mismatch) + ")");
		}
	}
}

/// Shells that are screened out between kept shells: the coefficients of the
/// shells behind them must not move. Spherical d to i shells used to keep
/// the coefficients of a screened shell in the reduced vector.
void TestScreenedShells() {
	const std::vector<CPoint3D> positions = {CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(0.6f, 0.2f, -0.3f), CPoint3D(-0.4f, 0.5f, 0.3f)};
	const int types[] = {SShell, PShell, DShell, FShell, GShell, HShell, IShell};
	for (bool spherical : {false, true}) {
		for (int type : types) {
			// Atom 1 owns the shell that gets screened out (its coefficients are zero).
			const std::vector<std::vector<int> > shells = {{SShell, type}, {type, PShell}, {SShell, type}};
			SyntheticBasis sb(shells, positions, spherical);
			std::vector<float> mo = Coefficients(sb.numFunctions);
			long ivec = 0;
			const long zeroShell = sb.basis.BasisMap[2];
			for (long ishell = 0; ishell < zeroShell; ishell++) ivec += sb.basis.Shells[ishell].GetNumFuncs(spherical);
			const long count = sb.basis.Shells[zeroShell].GetNumFuncs(spherical);
			for (long i = 0; i < count; i++) mo[static_cast<size_t>(ivec + i)] = 0.0f;

			long screened = 0;
			double largest = 0.0;
			const double mismatch = StreamlinedMismatch(sb, mo, spherical, screened, largest);
			const std::string name = std::string(spherical ? "spherical" : "cartesian") + " shell type " + std::to_string(type)
				+ " screened out";
			Check(screened == 1 && largest > 0.0, name + ": only the zeroed shell is screened, orbital not zero");
			Check(mismatch < 1.0e-4, name + ": streamlined grid matches CalculateMOAmplitude (relative error "
				  + std::to_string(mismatch) + ")");
		}
	}
}

/// Every spherical function of the d to i shells has a mean square of 1 over the unit sphere (the
/// common 1/sqrt(4pi) left out). Unlike a comparison of the two kernels this catches a wrong factor
/// that they share. Gauss-Legendre in cos(theta) and equal steps in phi integrate the square of
/// an i function (degree 12) exactly.
void TestSphericalNormalization() {
	// The nonnegative nodes and the weights of the 7 point Gauss-Legendre rule on [-1, 1].
	const double nodes[4] = {0.0, 0.4058451513773972, 0.7415311855993945, 0.9491079123427585};
	const double weights[4] = {0.4179591836734694, 0.3818300505051189, 0.2797053914892767,
							   0.1294849661688697};
	const int numPhi = 16;
	const double pi = std::acos(-1.0);
	for (int type : {DShell, FShell, GShell, HShell, IShell}) {
		const SyntheticBasis sb({{type}}, {CPoint3D(0.0f, 0.0f, 0.0f)}, true);
		const BasisShell & shell = sb.basis.Shells[0];
		double radial = 0.0; // the contracted exponential at r = 1
		for (long i = 0; i < shell.NumPrims; i++)
			radial += shell.NormCoef[i] * std::exp(-static_cast<double>(shell.Exponent[i]));
		for (long f = 0; f < sb.numFunctions; f++) {
			std::vector<float> unit(static_cast<size_t>(sb.numFunctions), 0.0f);
			unit[static_cast<size_t>(f)] = 1.0f;
			double meanSquare = 0.0;
			for (int k = -3; k <= 3; k++) {
				const double cosTheta = k < 0 ? -nodes[-k] : nodes[k];
				const double sinTheta = std::sqrt(1.0 - cosTheta * cosTheta);
				for (int j = 0; j < numPhi; j++) {
					const double phi = 2.0 * pi * j / numPhi;
					const double value =
						CalculateMOAmplitude(static_cast<float>(sinTheta * std::cos(phi)),
											 static_cast<float>(sinTheta * std::sin(phi)),
											 static_cast<float>(cosTheta), sb.atoms.data(),
											 &sb.basis, unit.data(), 1, true) /
						radial;
					meanSquare += 0.5 * weights[std::abs(k)] / numPhi * value * value;
				}
			}
			Check(std::fabs(meanSquare - 1.0) < 1.0e-4,
				  "spherical shell type " + std::to_string(type) + " function " +
					  std::to_string(f) + ": mean square over the unit sphere is 1 (" +
					  std::to_string(meanSquare) + ")");
		}
	}
}

/// "Reverse phase" flips the sign of the orbital: the grid is the negative of
/// the plain one. (The streamlined path used to ignore the flag.)
void TestPhaseChange(const char * input) {
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(input)) <= 0) {
		Check(false, std::string("read ") + input);
		return;
	}
	Frame * frame = data.GetCurrentFramePtr();
	if (CoreAccess::Orbitals(*frame).empty()) {
		Check(false, std::string(input) + " has orbitals");
		return;
	}
	std::vector<float> grids[2];
	float gridMax[2] = {0.0f, 0.0f};
	for (int reversed = 0; reversed < 2; reversed++) {
		Orb3DSurface surface(gPreferences);
		surface.SetNumGridPoints(12);
		surface.SetTargetSet(0);
		surface.SetTargetOrb(CoreAccess::Orbitals(*frame)[0]->NumOccupiedAlphaOrbs - 1);
		surface.SetPhaseChange(reversed != 0);
		Progress p;
		surface.CalculateMOGrid(&data, &p);
		grids[reversed] = CoreAccess::Grid(surface);
		gridMax[reversed] = surface.GetGridMax();
	}
	bool negated = !grids[0].empty() && grids[0].size() == grids[1].size();
	bool nonzero = false;
	for (size_t i = 0; negated && i < grids[0].size(); i++) {
		if (grids[0][i] != 0.0f) nonzero = true;
		if (grids[1][i] != -grids[0][i]) negated = false;
	}
	Check(nonzero, "the HOMO grid is not zero");
	Check(negated, "reversed phase grid is the negative of the plain grid");
	Check(gridMax[0] == gridMax[1] && gridMax[0] > 0.0f, "reversing the phase keeps GridMax");
}

/// An atom whose basis map entries are -1 (no basis functions) or point past
/// the shells must not be indexed into Shells: it has no shells, and the
/// atoms around it still get their own coefficients.
void TestAtomWithoutBasis() {
	const std::vector<CPoint3D> positions = {CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(0.6f, 0.2f, -0.3f), CPoint3D(-0.4f, 0.5f, 0.3f)};
	const long maps[][2] = {{-1, -1}, {0, -1}, {-1, 0}, {5, 99}};
	for (const long * entry : maps) {
		const std::vector<std::vector<int> > shells = {{SShell, PShell}, {}, {DShell}};
		SyntheticBasis sb(shells, positions, false);
		sb.basis.BasisMap[2] = entry[0];
		sb.basis.BasisMap[3] = entry[1];
		const std::string name = "basis map (" + std::to_string(entry[0]) + ", " + std::to_string(entry[1]) + ") of an atom";
		const std::vector<float> mo = Coefficients(sb.numFunctions);
		std::vector<int> atomScreen, shellScreen, shellTypes, shellIndex;
		std::vector<CPoint3D> atomList;
		std::vector<short> shellsPerAtom;
		std::vector<float> reducedVector;
		SetupMOScreens(&sb.basis, mo.data(), sb.atoms.data(), atomScreen, shellScreen, 3, atomList, shellsPerAtom,
					   reducedVector, shellTypes, shellIndex, false);
		Check(shellScreen.size() == 3 && reducedVector.size() == mo.size(), name + ": the screens hold the three shells of the other atoms");
		long screened = 0;
		double largest = 0.0;
		const double mismatch = StreamlinedMismatch(sb, mo, false, screened, largest);
		Check(screened == 0 && largest > 0.0, name + ": only the shells of the other atoms are counted");
		Check(mismatch < 1.0e-4, name + ": streamlined grid matches CalculateMOAmplitude (relative error "
			  + std::to_string(mismatch) + ")");
	}
}


/// The other functions that walk the shells of every atom must give an atom with a basis map entry
/// outside Shells no shells, rather than index Shells with it (run under ASan to see the difference).
void TestBasisMapConsumers() {
	const std::vector<CPoint3D> positions = {CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(0.6f, 0.2f, -0.3f), CPoint3D(-0.4f, 0.5f, 0.3f)};
	const long maps[][2] = {{-1, -1}, {0, -1}, {-1, 0}, {5, 99}};
	for (const long * entry : maps) {
		const std::vector<std::vector<int> > shells = {{SShell, PShell}, {}, {DShell}};
		SyntheticBasis sb(shells, positions, false);
		sb.basis.BasisMap[2] = entry[0];
		sb.basis.BasisMap[3] = entry[1];
		sb.basis.NumFuncs = sb.numFunctions;
		const std::string name = "basis map (" + std::to_string(entry[0]) + ", " + std::to_string(entry[1]) + ") of an atom: ";
		const long numFuncs = sb.numFunctions;
		const std::vector<float> mo = Coefficients(numFuncs);

		Check(sb.basis.AtomShells(1).last < sb.basis.AtomShells(1).first, name + "AtomShells is empty");
		Check(sb.basis.AtomShells(-1).last < sb.basis.AtomShells(-1).first
			  && sb.basis.AtomShells(3).last < sb.basis.AtomShells(3).first, name + "AtomShells of an atom outside the map is empty");
		Check(sb.basis.GetNumBasisFuncs(true) == 1 + 3 + 5, name + "GetNumBasisFuncs counts the other atoms' functions");
		Check(sb.basis.GetNumBasisFuncs(false) == numFuncs, name + "GetNumBasisFuncs without spherical harmonics");

		std::vector<long> index(static_cast<size_t>(numFuncs));
		sb.basis.GetShellIndexArray(index.data());
		Check(index[0] == 0 && index[1] == 1 && index[2] == 4, name + "GetShellIndexArray skips the atom");

		std::vector<float> ao(static_cast<size_t>(numFuncs), 0.0f);
		CalculateAOAmplitudeVector(0.3f, -0.2f, 0.5f, sb.atoms.data(), &sb.basis, ao.data(), 3);
		double dot = 0.0;
		for (long i = 0; i < numFuncs; i++) dot += static_cast<double>(ao[static_cast<size_t>(i)]) * mo[static_cast<size_t>(i)];
		const float reference = CalculateMOAmplitude(0.3f, -0.2f, 0.5f, sb.atoms.data(), &sb.basis, mo.data(), 3, false);
		Check(std::fabs(dot - reference) < 1.0e-4 * (1.0 + std::fabs(reference)), name + "CalculateAOAmplitudeVector agrees with CalculateMOAmplitude");

		OrbitalRec orbitals(1, 0, numFuncs);
		orbitals.Vectors = mo;
		orbitals.NumOccupiedAlphaOrbs = 1;
		orbitals.setOrbitalWavefunctionType(TypeOfWavefunction::RHF);
		Matrix4D identity;
		InitRotationMatrix(identity);
		orbitals.RotateVectors(identity, &sb.basis, 3);
		double moved = 0.0;
		for (long i = 0; i < numFuncs; i++)
			moved = std::max(moved, static_cast<double>(std::fabs(orbitals.Vectors[static_cast<size_t>(i)] - mo[static_cast<size_t>(i)])));
		Check(moved < 1.0e-5, name + "RotateVectors by the identity leaves the vectors");

		Frame frame(NULL);
		for (const CPoint3D & position : positions) frame.AddAtom(1, position);
		AODensity * density = orbitals.GetAODensity(&sb.basis, 3);
		GaussHermiteData hermite;
		InitGaussHermite(&hermite);
		float electronic = 0.0f, nuclear = 0.0f;
		const float potential = frame.CalculateMEP(0.3f, -0.2f, 0.5f, &sb.basis, density, &hermite, &electronic, &nuclear);
		Check(density != NULL && std::isfinite(potential) && std::isfinite(electronic), name + "CalculateMEP gives a finite potential");
	}
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <input>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "unable to load preferences\n");
		return 2;
	}
	TestEveryShellType();
	TestScreenedShells();
	TestSphericalNormalization();
	TestAtomWithoutBasis();
	TestBasisMapConsumers();
	TestPhaseChange(argv[2]);
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
