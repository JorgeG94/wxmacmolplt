/*
 * Pins the text BasisShell::GetLabel returns for every shell type, Cartesian
 * and spherical harmonic, and every function number of the shell plus the
 * numbers just outside it (-1 and one past the last function), which return
 * the shell letter or nothing. The expectations are literals: they were
 * produced from the switch-statement implementation that the label tables
 * replaced (the two agreed on all 173 combinations), so a change in the
 * output shows up here. Odd labels are kept as they are, for example the
 * spherical I labels that lack a closing parenthesis.
 *
 * The only caller is the surface dialog (src/app/surfaceDlg.cpp), which fills
 * a list of orbital function names with it, so no data or scene golden sees
 * the labels.
 *
 * Usage: core_basis_labels_test
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "BasisSet.h"

#include <cstdio>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

struct LabelCase {
	short shellType;
	bool spherical;
	long numFuncs;
	/// Labels for function numbers -1, 0, ..., numFuncs.
	std::vector<std::string> labels;
};

static const LabelCase kCases[] = {
	{LShell, false, 4, {"P", "S", "Px", "Py", "Pz", "P"}},
	{SShell, false, 1, {"P", "S", "Px"}},
	{PShell, false, 3, {"P", "Px", "Py", "Pz", "P"}},
	{DShell, false, 6, {"D", "Dx2", "Dy2", "Dz2", "Dxy", "Dxz", "Dyz", "D"}},
	{FShell, false, 10, {"F", "Fx3", "Fy3", "Fz3", "Fx2y", "Fx2z", "Fxy2", "Fy2z", "Fxz2", "Fyz2", "Fxyz", "F"}},
	{GShell, false, 15, {"G", "Gx4", "Gy4", "Gz4", "Gx3y", "Gx3z", "Gxy3", "Gy3z", "Gxz3", "Gyz3", "Gx2y2", "Gx2z2", "Gy2z2", "Gx2yz", "Gxy2z", "Gxyz2", "G"}},
	{HShell, false, 21, {"", "Hx5", "Hy5", "Hz5", "Hx4y", "Hx4z", "Hxy4", "Hy4z", "Hxz4", "Hyz4", "Hx3y2", "Hx3z2", "Hx2y3", "Hy3z2", "Hx2z3", "Hy2z3", "Hx3yz", "Hxy3z", "Hxyz3", "Hx2y2z", "Hx2yz2", "Hxy2z2", ""}},
	{IShell, false, 28, {"", "Ix6", "Iy6", "Iz6", "Ix5y", "Ix5z", "Ixy5", "Iy5z", "Ixz5", "Iyz5", "Ix4y2", "Ix4z2", "Ix2y4", "Iy4z2", "Ix2z4", "Iy2z4", "Ix4yz", "Ixy4z", "Ixyz4", "Ix3y3", "Ix3z3", "Iy3z3", "Ix3y2z", "Ix3yz2", "Ix2y3z", "Ixy3z2", "Ix2yz3", "Ixy2z3", "Ix2y2z2", ""}},
	{LShell, true, 4, {"P", "S", "Px", "Py", "Pz", "P"}},
	{SShell, true, 1, {"P", "S", "Px"}},
	{PShell, true, 3, {"P", "Px", "Py", "Pz", "P"}},
	{DShell, true, 5, {"D", "Dxy", "Dyz", "D3z2-r2", "Dxz", "Dx2-y2", "D"}},
	{FShell, true, 7, {"F", "Fx3-3xy2", "Fx2z-y2z", "Fx(5z2-r2)", "Fz(5z2-3r2)", "Fy(5z2-r2)", "Fxyz", "F3x2y-y3", "F"}},
	{GShell, true, 9, {"G", "Gx4+y4-6x2y2", "Gxz(x2-3y2)", "G(x2-y2)(7z2-r2)", "Gxz(7z2-3r2)", "G35z4-30z2r2+3r4", "Gyz(7z2-3r2)", "Gxy(7z2-r2)", "Gyz(3x2-y2)", "Gxy(x2-y2)", "G"}},
	{HShell, true, 11, {"H", "Hx5-10x3y2+5xy4", "Hz(x4+y4-6x2y2)", "H(x3-3xy2)(9z2-r2)", "H(x2-y2)(3z3-zr2)", "H21xz4-14xz2r2+xr4", "H63z5-70z3r2+15zr4", "H21yz4-14yz2r2+yr4", "Hxyz(3z3-zr2)", "H(3x2y-y3)(9z2-r2)", "Hz(x3y-xy3)", "H5x4y-10x2y3+5y5", "H"}},
	{IShell, true, 13, {"I", "Ix6-15x4y2+15x2y4-y6", "Ixz(x4+5y4-10x2y2)", "I(x4+y4-6x2y2)(11z2-r2)", "I(x3-3xy2)z(11z2-3r2)", "I(x2-y2)(33z4-18z2r2+r4)", "Ixz(33z4-30z2r2+5r4", "I231z6-315z4r2+105z2r4-5r6", "Iyz(33z4-30z2r2+5r4", "Ixy(33z4-18z2r2+r4)", "Iz(11z2-3r2)(3x2y-y3)", "Ixy(x2-y2)(11z2-r2)", "Iyz(y4+5x4-10x2y2)", "Ixy(3x4-10x2y2+3y4", "I"}},
};

static std::string Label(const BasisShell & shell, short func, bool spherical) {
	char buffer[64] = {0};
	shell.GetLabel(buffer, func, spherical);
	return buffer;
}

int main() {
	for (const LabelCase & c : kCases) {
		BasisShell shell;
		shell.ShellType = c.shellType;
		const std::string name = std::string(c.spherical ? "spherical" : "Cartesian") + " shell type " +
			std::to_string(c.shellType);
		Check(shell.GetNumFuncs(c.spherical) == c.numFuncs, name + " has " + std::to_string(c.numFuncs) + " functions");
		bool ok = c.labels.size() == static_cast<size_t>(c.numFuncs + 2);
		for (long f = -1; f <= c.numFuncs && ok; f++) {
			const std::string got = Label(shell, static_cast<short>(f), c.spherical);
			const std::string & want = c.labels[static_cast<size_t>(f + 1)];
			if (got != want) {
				printf("  function %ld: got \"%s\", expected \"%s\"\n", f, got.c_str(), want.c_str());
				ok = false;
			}
		}
		Check(ok, name + " labels");
		// Far outside the table: still a terminated string (the longest label has 26 characters).
		Check(Label(shell, 1000, c.spherical).size() <= 26, name + " function 1000 gives a short string");
		Check(Label(shell, -1000, c.spherical).size() <= 26, name + " function -1000 gives a short string");
	}
	return gFailures ? 1 : 0;
}
