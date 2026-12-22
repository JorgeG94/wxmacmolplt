/*
 * Defects of the GAMESS input options that a deck reference does not state on
 * its own: what the setters store. Core library only.
 *
 * Usage: core_deck_defects_test
 */

#include "Globals.h"
#include "InputData.h"

#include <cstdio>
#include <string>

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	if (!ok) {
		std::printf("FAIL: %s\n", what.c_str());
		gFailures++;
	}
}

/// $STATPT IFOLOW: the mode followed by a saddle point search.
void CheckModeFollow() {
	StatPtGroup opt;
	Check(opt.GetModeFollow() == 1, "IFOLOW is 1 by default");
	opt.SetModeFollow(3);
	Check(opt.GetModeFollow() == 3, "SetModeFollow(3) stores 3");
	opt.SetModeFollow(0);
	opt.SetModeFollow(-2);
	Check(opt.GetModeFollow() == 3, "SetModeFollow ignores numbers below 1");
}

} // namespace

int main() {
	CheckModeFollow();
	std::printf("%d failures\n", gFailures);
	return gFailures == 0 ? 0 : 1;
}
