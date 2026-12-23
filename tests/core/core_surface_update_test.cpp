/*
 * Checks that UpdateData copies the settings of the edited surface (the
 * argument) into the surface it is called on, for the total density surfaces
 * and the surfaces next to them. The edit dialogs apply their changes this way.
 *
 * Usage: core_surface_update_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "Prefs.h"
#include "SurfaceTypes.h"
#include "TestPrefs.h"

#include <cstdio>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

namespace {

/// The edited copy has an orbital set and a point count that the original does not.
void TestTotalDensity2D() {
	TEDensity2DSurface original(gPreferences);
	TEDensity2DSurface edited(gPreferences);
	original.setTargetOrbSet(-1);
	original.SetNumGridPoints(20);
	edited.setTargetOrbSet(3);
	edited.SetNumGridPoints(41);
	edited.SetNumContours(7);
	original.UpdateData(&edited);
	Check(original.getTargetOrbSet() == 3, "TEDensity2DSurface::UpdateData takes the orbital set of the argument");
	Check(edited.getTargetOrbSet() == 3, "TEDensity2DSurface::UpdateData leaves the argument's orbital set alone");
	Check(original.GetNumGridPoints() == 41 && original.GetNumContours() == 7,
		  "TEDensity2DSurface::UpdateData takes the grid points and contours of the argument");
}

void TestTotalDensity1D() {
	TEDensity1DSurface original(gPreferences);
	TEDensity1DSurface edited(gPreferences);
	original.setTargetOrbSet(-1);
	edited.setTargetOrbSet(2);
	original.UpdateData(&edited);
	Check(original.getTargetOrbSet() == 2, "TEDensity1DSurface::UpdateData takes the orbital set of the argument");
	Check(edited.getTargetOrbSet() == 2, "TEDensity1DSurface::UpdateData leaves the argument's orbital set alone");
}

void TestSiblings() {
	TEDensity3DSurface ted3(gPreferences), ted3Edit(gPreferences);
	ted3Edit.setTargetOrbSet(4);
	ted3.UpdateData(&ted3Edit);
	Check(ted3.getTargetOrbSet() == 4, "TEDensity3DSurface::UpdateData takes the orbital set of the argument");
	MEP2DSurface mep2(gPreferences), mep2Edit(gPreferences);
	mep2Edit.setTargetOrbSet(5);
	mep2.UpdateData(&mep2Edit);
	Check(mep2.getTargetOrbSet() == 5, "MEP2DSurface::UpdateData takes the orbital set of the argument");
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "unable to load preferences\n");
		return 2;
	}
	TestTotalDensity2D();
	TestTotalDensity1D();
	TestSiblings();
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
