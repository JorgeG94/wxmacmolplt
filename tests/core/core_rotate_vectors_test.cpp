/*
 * Checks OrbitalRec::RotateVectors by a property rather than a reference
 * file: rotating the coordinates and the MO coefficients with the same matrix
 * must leave every MO amplitude unchanged, that is
 *   amplitude(R r; R atoms, rotated vectors) == amplitude(r; atoms, vectors).
 *
 * Two kinds of input are used:
 *   - GAMESS logs that carry orbitals and d shells (S, P, L and D shells;
 *     none of the 49 examples has f or higher shells), read by the core reader;
 *     exam13 was run with ISPHER=1; GAMESS still writes Cartesian vectors then;
 *   - a synthetic two-atom basis with S, L, P, D, F, G, H and I shells and
 *     random alpha and beta MO vectors, so that every shell type is rotated;
 *   - the same with the spherical harmonic shell types (2l+1 functions per
 *     shell) mixed with Cartesian ones. No reader produces such shells.
 * The spherical i shell is checked separately, see CheckSphericalI.
 *
 * Tolerance: the vectors, coefficients and amplitudes are float (epsilon
 * 1.2e-7). Rotating a d to i shell sums up to a few dozen products of three matrix
 * elements per coefficient and the amplitude sums over some tens of
 * functions, so a handful of rounding errors of a few 1e-7 relative to the
 * largest amplitude are expected. The test allows 1e-4 of the largest
 * amplitude it samples (plus 1e-6 absolute); a wrong coefficient in any shell
 * changes the amplitude by far more than that, which the test checks by
 * requiring the unrotated vectors at the rotated points to be off by at
 * least 100 times the tolerance.
 *
 * Usage: core_rotate_vectors_test <MacMolPlt.Prefs.xml> <source directory>
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "BasisSet.h"
#include "BFiles.h"
#include "FileReader.h"
#include "Frame.h"
#include "Geometries.h"
#include "MyTypes.h"
#include "Math3D.h"
#include "OrbitalsInternal.h"
#include "Prefs.h"
#include "Progress.h"
#include "TestPrefs.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

class SceneBuilderTestAccess {
public:
	static const std::vector<mpAtom> & Atoms(const Frame & f) {return f.Atoms;}
};

static bool ReadLog(const std::string & path, MoleculeData & data) {
	FILE * f = fopen(path.c_str(), "rb");
	if (!f) return false;
	long result = 0;
	{
		BufferFile buffer(f, false);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		result = reader.OpenGAMESSlog(&buffer, false, 1, 0.0f);
		if (reader.Aborted()) result = 0;
	}
	fclose(f);
	return result > 0;
}

/// Deterministic pseudo random numbers in [-1, 1) so the test does not depend on the C library.
class Random {
	unsigned long long state;
public:
	explicit Random(unsigned long long seed) : state(seed) {}
	float Next() {
		state = state * 6364136223846793005ULL + 1442695040888963407ULL;
		return static_cast<float>(static_cast<double>(state >> 40) / 8388608.0 - 1.0);
	}
};

/// A proper rotation about no axis in particular (Euler angles in degrees).
static void MakeRotation(Matrix4D rotation) {
	InitRotationMatrix(rotation);
	EulerAnglesToMatrix(rotation, 35.0f, 110.0f, -62.0f);
}

static bool IsOrthogonal(const Matrix4D m) {
	for (int i = 0; i < 3; i++) {
		for (int j = 0; j < 3; j++) {
			double dot = 0.0;
			for (int k = 0; k < 3; k++) dot += static_cast<double>(m[i][k]) * m[j][k];
			if (std::fabs(dot - (i == j ? 1.0 : 0.0)) > 1.0e-6) return false;
		}
	}
	return true;
}

static CPoint3D Rotated(const Matrix4D rotation, const CPoint3D & p) {
	CPoint3D out;
	Rotate3DOffset(rotation, p, &out);
	return out;
}

/// Amplitudes of the first few orbitals of one vector set at the sample points.
static std::vector<float> Amplitudes(const std::vector<float> & vectors, long numOrbs, long numFuncs,
		const std::vector<mpAtom> & atoms, const BasisSet & basis, const std::vector<CPoint3D> & points) {
	std::vector<float> result;
	for (long orb = 0; orb < numOrbs; orb++) {
		for (const CPoint3D & p : points) {
			result.push_back(CalculateMOAmplitude(p.x, p.y, p.z, atoms.data(), &basis,
				&vectors[static_cast<size_t>(orb) * numFuncs], static_cast<long>(atoms.size()), false));
		}
	}
	return result;
}

/// The sample points (Bohr): near each of the first atoms, offset in all three directions.
static std::vector<CPoint3D> SamplePoints(const std::vector<mpAtom> & atoms) {
	static const float offsets[4][3] = {{0.8f, -0.5f, 0.6f}, {-1.1f, 0.4f, 0.9f}, {0.3f, 1.2f, -0.7f}, {-0.6f, -0.9f, -1.0f}};
	std::vector<CPoint3D> points;
	for (size_t a = 0; a < atoms.size() && a < 3; a++) {
		for (const auto & o : offsets) {
			CPoint3D p;
			p.x = atoms[a].Position.x * kAng2BohrConversion + o[0];
			p.y = atoms[a].Position.y * kAng2BohrConversion + o[1];
			p.z = atoms[a].Position.z * kAng2BohrConversion + o[2];
			points.push_back(p);
		}
	}
	return points;
}

/// Rotates the vector sets and the geometry together and compares the amplitudes.
static void CheckRotation(const std::string & label, std::vector<mpAtom> atoms, BasisSet & basis, OrbitalRec & orbs) {
	Matrix4D rotation;
	MakeRotation(rotation);
	Check(IsOrthogonal(rotation), label + ": test rotation is orthogonal");

	const long numFuncs = basis.GetNumBasisFuncs(false);
	const long numAlpha = std::min<long>(orbs.NumAlphaOrbs, 8);
	const long numBeta = std::min<long>(orbs.NumBetaOrbs, 8);
	const std::vector<CPoint3D> points = SamplePoints(atoms);

	const std::vector<float> beforeA = Amplitudes(orbs.Vectors, numAlpha, numFuncs, atoms, basis, points);
	const std::vector<float> beforeB = Amplitudes(orbs.VectorsB, numBeta, numFuncs, atoms, basis, points);

	std::vector<mpAtom> rotatedAtoms(atoms);
	for (mpAtom & a : rotatedAtoms) a.Position = Rotated(rotation, a.Position);
	std::vector<CPoint3D> rotatedPoints;
	for (const CPoint3D & p : points) rotatedPoints.push_back(Rotated(rotation, p));

	// Without rotating the vectors the amplitudes must change a lot, or the test proves nothing.
	const std::vector<float> staleA = Amplitudes(orbs.Vectors, numAlpha, numFuncs, rotatedAtoms, basis, rotatedPoints);
	float scale = 0.0f;
	for (float v : beforeA) scale = std::max(scale, std::fabs(v));
	for (float v : beforeB) scale = std::max(scale, std::fabs(v));
	const float tolerance = 1.0e-4f * scale + 1.0e-6f;
	float staleError = 0.0f;
	for (size_t i = 0; i < staleA.size(); i++) staleError = std::max(staleError, std::fabs(staleA[i] - beforeA[i]));
	Check(scale > 0.0f && staleError > 100.0f * tolerance,
		label + ": unrotated vectors give different amplitudes (" + std::to_string(staleError) + ")");

	orbs.RotateVectors(rotation, &basis, static_cast<long>(atoms.size()));

	const std::vector<float> afterA = Amplitudes(orbs.Vectors, numAlpha, numFuncs, rotatedAtoms, basis, rotatedPoints);
	const std::vector<float> afterB = Amplitudes(orbs.VectorsB, numBeta, numFuncs, rotatedAtoms, basis, rotatedPoints);
	float worst = 0.0f;
	for (size_t i = 0; i < afterA.size(); i++) worst = std::max(worst, std::fabs(afterA[i] - beforeA[i]));
	for (size_t i = 0; i < afterB.size(); i++) worst = std::max(worst, std::fabs(afterB[i] - beforeB[i]));
	Check(worst <= tolerance, label + ": amplitudes unchanged by rotating coordinates and vectors (largest difference " +
		std::to_string(worst) + ", tolerance " + std::to_string(tolerance) + ", " +
		std::to_string(beforeA.size() + beforeB.size()) + " amplitudes)");
}

static bool HasShell(const BasisSet & basis, short type) {
	for (const BasisShell & s : basis.Shells) if (s.ShellType == type) return true;
	return false;
}

static void CheckLog(const std::string & src, const char * file) {
	MoleculeData data(NULL);
	const std::string path = src + "/tests/golden/inputs/gamess/" + file;
	const BasisSet * basis = ReadLog(path, data) ? data.GetBasisSet() : nullptr;
	const std::vector<OrbitalRec *> * orbSets = data.GetCurrentFramePtr()->GetOrbitalSetVector();
	if (!basis || orbSets->empty()) {
		Check(false, std::string(file) + " reads with a basis and orbitals");
		return;
	}
	Check(HasShell(*basis, DShell), std::string(file) + " has d shells");
	const std::vector<mpAtom> atoms = SceneBuilderTestAccess::Atoms(*data.GetCurrentFramePtr());
	for (size_t set = 0; set < orbSets->size(); set++) {
		OrbitalRec & orbs = *(*orbSets)[set];
		if (orbs.Vectors.empty()) continue;
		const std::string label = std::string(file) + " orbital set " + std::to_string(set);
		Check(static_cast<long>(orbs.Vectors.size()) == orbs.NumAlphaOrbs * basis->GetNumBasisFuncs(false),
			label + " has Cartesian vector storage");
		CheckRotation(label, atoms, *const_cast<BasisSet *>(basis), orbs);
	}
}

/// Two atoms, one shell of each of the given types on each, random alpha and beta vectors.
static void CheckSynthetic(const std::string & label, const std::vector<short> & types) {
	std::vector<mpAtom> atoms(2);
	atoms[0].Position.x = 0.0f; atoms[0].Position.y = 0.0f; atoms[0].Position.z = 0.0f;
	atoms[1].Position.x = 1.1f; atoms[1].Position.y = -0.4f; atoms[1].Position.z = 0.7f;

	BasisSet basis(2, static_cast<long>(2 * types.size()));
	Random rng(12345);
	for (long atom = 0; atom < 2; atom++) {
		basis.BasisMap[2 * atom] = static_cast<long>(basis.Shells.size());
		for (size_t t = 0; t < types.size(); t++) {
			BasisShell shell;
			shell.ShellType = types[t];
			shell.NumPrims = 2;
			const size_t width = (types[t] == LShell || types[t] == SHLShell) ? 4 : 2;
			shell.Exponent = {0.35f + 0.1f * static_cast<float>(t), 1.4f + 0.2f * static_cast<float>(atom)};
			shell.NormCoef.assign(width, 0.0f);
			for (float & c : shell.NormCoef) c = 0.5f + 0.4f * std::fabs(rng.Next());
			shell.InputCoef = shell.NormCoef;
			basis.Shells.push_back(shell);
			basis.NumFuncs += shell.GetNumFuncs(false);
			basis.NumShells++;
		}
		basis.BasisMap[2 * atom + 1] = static_cast<long>(basis.Shells.size()) - 1;
	}
	const long numFuncs = basis.NumFuncs;
	OrbitalRec orbs(5, 4, numFuncs);
	for (float & v : orbs.Vectors) v = rng.Next();
	for (float & v : orbs.VectorsB) v = rng.Next();
	CheckRotation(label, atoms, basis, orbs);
}

/**
 * The spherical i shell. CalculateMOAmplitude evaluates its function 1 with one
 * power of z too many (x*z*z*(x4-10x2y2+5y4), degree 7), so its amplitudes are
 * not those of an l = 6 shell and cannot be preserved by any rotation. The
 * amplitude here is built from the amplitudes of the single functions with that
 * z divided out again. When the kernel is fixed this division must be removed.
 * One i shell on an atom at the origin, so the z is that of the point.
 */
static void CheckSphericalI() {
	std::vector<mpAtom> atoms(1);
	atoms[0].Position.x = 0.0f;
	atoms[0].Position.y = 0.0f;
	atoms[0].Position.z = 0.0f;
	BasisSet basis(1, 1);
	BasisShell shell;
	shell.ShellType = SHIShell;
	shell.NumPrims = 1;
	shell.Exponent = {0.5f};
	shell.NormCoef = {1.0f};
	shell.InputCoef = shell.NormCoef;
	basis.Shells.push_back(shell);
	basis.BasisMap[0] = 0;
	basis.BasisMap[1] = 0;
	basis.NumShells = 1;
	basis.NumFuncs = 13;

	Matrix4D rotation;
	MakeRotation(rotation);
	Random rng(99);
	OrbitalRec orbs(4, 0, 13);
	for (float & v : orbs.Vectors) v = rng.Next();
	const std::vector<float> original = orbs.Vectors;
	orbs.RotateVectors(rotation, &basis, 1);

	auto amplitude = [&](const float * coefficients, const CPoint3D & p) {
		float sum = 0.0f;
		for (int f = 0; f < 13; f++) {
			std::vector<float> unit(13, 0.0f);
			unit[static_cast<size_t>(f)] = 1.0f;
			float value =
				CalculateMOAmplitude(p.x, p.y, p.z, atoms.data(), &basis, unit.data(), 1, false);
			if (f == 1) value /= p.z;
			sum += coefficients[f] * value;
		}
		return sum;
	};
	float scale = 0.0f, worst = 0.0f;
	long count = 0;
	for (const CPoint3D & p : SamplePoints(atoms)) {
		const CPoint3D q = Rotated(rotation, p);
		if (std::fabs(p.z) < 0.2f || std::fabs(q.z) < 0.2f) continue; //too close to divide by z
		for (size_t orb = 0; orb < 4; orb++) {
			const float before = amplitude(&original[13 * orb], p);
			scale = std::max(scale, std::fabs(before));
			worst = std::max(worst, std::fabs(amplitude(&orbs.Vectors[13 * orb], q) - before));
			count++;
		}
	}
	const float tolerance = 1.0e-4f * scale + 1.0e-6f;
	Check(count >= 8 && scale > 0.0f && worst <= tolerance,
		  "spherical i shell: amplitudes unchanged (largest difference " + std::to_string(worst) +
			  ", tolerance " + std::to_string(tolerance) + ", " + std::to_string(count) +
			  " amplitudes)");
}

int main(int argc, char ** argv) {
	if (argc != 3) {
		fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory>\n", argv[0]);
		return 2;
	}
	Check(LoadTestPreferences(argv[1]), "default preferences read");
	const std::string src(argv[2]);
	CheckLog(src, "exam18.log");	// SBKJC ECP: S, P, L and D shells
	CheckLog(src, "exam15.log");
	CheckLog(src, "exam43.log");
	CheckLog(src, "exam13.log"); // ISPHER=1, Cartesian vectors
	CheckSynthetic("synthetic S/L/P/D/F/G/H/I basis",
				   {SShell, LShell, PShell, DShell, FShell, GShell, HShell, IShell});
	// One type at a time, so a failure names it; the d shell after it moves if the count is wrong.
	CheckSynthetic("spherical S/L/P shells", {SHSShell, SHLShell, SHPShell, DShell});
	CheckSynthetic("spherical d shell", {SHDShell, DShell});
	CheckSynthetic("spherical f shell", {SHFShell, DShell});
	CheckSynthetic("spherical g shell", {SHGShell, DShell});
	CheckSynthetic("spherical h shell", {SHHShell, DShell});
	CheckSynthetic("spherical and Cartesian shells together",
				   {SHSShell, SHDShell, FShell, SHFShell, SHGShell, PShell, SHHShell, DShell});
	CheckSphericalI();
	return gFailures ? 1 : 0;
}
