/*
 * Checks that the basis written into a regenerated GAMESS $DATA group is the
 * basis that was read: GAMESS takes the written contraction coefficients as
 * applying to normalized primitives, so they must equal the shells'
 * InputCoef (what the log prints), with the same exponents.
 *
 * Usage: core_basis_test <MacMolPlt.Prefs.xml> <source directory>
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "BasisSet.h"
#include "Prefs.h"
#include "Progress.h"
#include "BFiles.h"
#include "FileReader.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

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

/// The text BasisSet::WriteBasis produces for one atom.
static std::string WriteAtomBasis(const BasisSet & basis, long atom) {
	FILE * f = tmpfile();
	if (!f) return std::string();
	{
		BufferFile out(f, true);
		basis.WriteBasis(&out, atom);
	}
	std::string text;
	rewind(f);
	char line[512];
	while (fgets(line, sizeof(line), f)) text += line;
	fclose(f);
	return text;
}

static bool Close(double a, double b) {
	return std::fabs(a - b) <= 1.0e-5 * std::fmax(1.0, std::fabs(b));
}

/// Parses the written shells of one atom and compares them with the basis.
static void CheckAtom(const BasisSet & written, const BasisSet & basis, long atom,
					  const std::string & label) {
	const std::string text = WriteAtomBasis(written, atom);
	size_t pos = 0;
	auto nextLine = [&](std::string & line) {
		if (pos >= text.size()) return false;
		size_t end = text.find('\n', pos);
		if (end == std::string::npos) end = text.size();
		line = text.substr(pos, end - pos);
		pos = end + 1;
		return true;
	};
	bool ok = true;
	std::string line;
	for (long s = basis.BasisMap[2*atom]; s <= basis.BasisMap[2*atom + 1] && ok; s++) {
		const BasisShell & shell = basis.Shells[s];
		char type = 0;
		int nprim = 0;
		if (!nextLine(line) || sscanf(line.c_str(), " %c %d", &type, &nprim) != 2 ||
			nprim != shell.NumPrims) {
			ok = false;
			break;
		}
		for (int p = 0; p < nprim && ok; p++) {
			int index = 0;
			double exponent = 0.0, c1 = 0.0, c2 = 0.0;
			const int want = (shell.ShellType == LShell) ? 4 : 3;
			if (!nextLine(line) ||
				sscanf(line.c_str(), "%d %lf %lf %lf", &index, &exponent, &c1, &c2) != want) {
				ok = false;
				break;
			}
			ok = (index == p + 1) && Close(exponent, shell.Exponent[p]) &&
				Close(c1, shell.InputCoef[p]);
			if (shell.ShellType == LShell)
				ok = ok && Close(c2, shell.InputCoef[p + shell.NumPrims]);
			if (!ok) printf("  atom %ld shell %ld prim %d: wrote \"%s\"\n", atom, s, p + 1, line.c_str());
		}
	}
	Check(ok, label + " atom " + std::to_string(atom) + " written coefficients equal input coefficients");
}

static void CheckLog(const std::string & src, const char * file) {
	MoleculeData data(NULL);
	const std::string path = src + "/tests/golden/inputs/gamess/" + file;
	if (!ReadLog(path, data) || !data.GetBasisSet()) {
		Check(false, std::string(file) + " reads with a basis");
		return;
	}
	const BasisSet & basis = *data.GetBasisSet();
	for (long atom = 0; atom < basis.MapLength; atom++)
		CheckAtom(basis, basis, atom, file);

	// Without InputCoef the writer has to undo the normalization itself.
	BasisSet stripped(basis);
	for (BasisShell & shell : stripped.Shells) shell.InputCoef.clear();
	for (long atom = 0; atom < basis.MapLength; atom++)
		CheckAtom(stripped, basis, atom, std::string(file) + " (normalized only)");
}

int main(int argc, char ** argv) {
	if (argc != 3) {
		fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory>\n", argv[0]);
		return 2;
	}
	Check(LoadTestPreferences(argv[1]), "default preferences read");
	const std::string src(argv[2]);
	CheckLog(src, "exam18.log");	// SBKJC ECP: S, P, L (two columns) and D shells
	CheckLog(src, "exam01.log");
	return gFailures ? 1 : 0;
}
