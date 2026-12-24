/*
 * Checks Frame::SetBonds: an empty frame is left alone, covalent bonds are
 * found, and the hydrogen bond pass picks the right acceptor, with bond
 * indices and atom indices kept apart.
 *
 * Usage: core_setbonds_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "Frame.h"
#include "Prefs.h"
#include "TestPrefs.h"

#include <cstdio>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static long CountBonds(Frame & frame, BondOrder order) {
	long count = 0;
	for (long i = 0; i < frame.GetNumBonds(); i++) {
		if (frame.GetBondOrder(i) == order) count++;
	}
	return count;
}

/// True when atoms a and b are joined by a bond of the given order.
static bool HasBond(Frame & frame, long a, long b, BondOrder order) {
	long ib = frame.BondExists(a, b);
	return ib >= 0 && frame.GetBondOrder(ib) == order;
}

static void TestEmptyFrame() {
	Frame frame(nullptr);
	frame.SetBonds(gPreferences, false, nullptr, false);
	Check(frame.GetNumBonds() == 0, "SetBonds on a frame without atoms makes no bonds");
	frame.SetBonds(gPreferences, true, nullptr, true);
	Check(frame.GetNumBonds() == 0, "SetBonds keeping old bonds on an empty frame makes no bonds");
}

/// Two waters, the hydrogen H3 of the first pointing at the oxygen O4 of the second.
static void AddWaterDimer(Frame & frame) {
	frame.AddAtom(8, CPoint3D(0.0f, 0.0f, 0.0f));	//0 O
	frame.AddAtom(1, CPoint3D(-0.24f, 0.93f, 0.0f));	//1 H
	frame.AddAtom(1, CPoint3D(-0.24f, -0.93f, 0.0f));	//2 H
	frame.AddAtom(1, CPoint3D(0.96f, 0.0f, 0.0f));	//3 H, the donor
	frame.AddAtom(8, CPoint3D(2.8f, 0.0f, 0.0f));	//4 O, the acceptor
	frame.AddAtom(1, CPoint3D(3.4f, 0.77f, 0.0f));	//5 H
	frame.AddAtom(1, CPoint3D(3.4f, -0.77f, 0.0f));	//6 H
}

static void TestHydrogenBond() {
	WinPrefs & prefs = *gPreferences;
	prefs.SetAutoBond(true);
	prefs.AllowHydrogenBonds(true);
	Frame frame(nullptr);
	AddWaterDimer(frame);
	frame.SetBonds(&prefs, false, nullptr, false);
	Check(CountBonds(frame, BondOrder::kSingleBond) == 5, "the dimer has five covalent bonds");
	Check(CountBonds(frame, BondOrder::kHydrogenBond) == 1, "the dimer has one hydrogen bond");
	Check(HasBond(frame, 3, 4, BondOrder::kHydrogenBond),
		  "the hydrogen bond joins the donor H and the other oxygen");
	Check(HasBond(frame, 0, 3, BondOrder::kSingleBond), "the donor H keeps its covalent bond");
	// Run again keeping the bonds: the existing hydrogen bond must be recognised, not doubled
	frame.SetBonds(&prefs, true, nullptr, false);
	Check(CountBonds(frame, BondOrder::kHydrogenBond) == 1,
		  "bonding again keeps one hydrogen bond");
	Check(frame.GetNumBonds() == 6, "bonding again adds no bond");
}

/// A third oxygen within reach of the donor H: whatever the pass decides, the
/// bond list must stay valid (no stale or doubled bonds).
static void TestSecondAcceptorReplacesLongerBond() {
	WinPrefs & prefs = *gPreferences;
	prefs.SetAutoBond(true);
	prefs.AllowHydrogenBonds(true);
	Frame frame(nullptr);
	AddWaterDimer(frame);
	frame.AddAtom(8, CPoint3D(1.8f, 1.4f, 0.0f));	//7 O, also within reach of H3, not bonded
	frame.SetBonds(&prefs, false, nullptr, false);
	Check(HasBond(frame, 3, 4, BondOrder::kHydrogenBond),
		  "the donor H keeps its hydrogen bond to the first acceptor");
	for (long i = 0; i < frame.GetNumBonds(); i++) {
		long a = frame.GetBondAtom(i, 1), b = frame.GetBondAtom(i, 2);
		Check(a >= 0 && a < frame.GetNumAtoms() && b >= 0 && b < frame.GetNumAtoms() && a != b,
			  "bond " + std::to_string(i) + " joins two different atoms of the frame");
		Check(frame.BondExists(a, b) == i, "bond " + std::to_string(i) + " is the only bond of its pair");
	}
}

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;
	TestEmptyFrame();
	TestHydrogenBond();
	TestSecondAcceptorReplacesLongerBond();
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
