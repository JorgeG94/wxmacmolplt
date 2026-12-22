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

/// Setters given an enum value outside its range keep what they had.
void CheckEnumRanges() {
	ControlGroup control;
	control.SetRunType(NACMERun);
	control.SetRunType(NumGAMESSRunTypes);
	Check(control.GetRunType() == NACMERun, "SetRunType rejects NumGAMESSRunTypes");
	control.SetSCFType(GAMESS_RHF);
	Check(control.SetSCFType("invalid") == GAMESS_Invalid_SCFType &&
			  control.GetSCFType() == GAMESS_RHF,
		  "SetSCFType rejects the text \"invalid\"");
	control.SetCIType(CI_CIS);
	control.SetCIType(NumCITypes);
	control.SetCIType(static_cast<CIRunType>(-1));
	Check(control.GetCIType() == CI_CIS, "SetCIType rejects values outside the CI types");
	control.SetCIType(CI_None);
	control.SetCCType(CC_CCD);
	control.SetCCType(NumCCTypes);
	control.SetCCType(static_cast<CCRunType>(-1));
	Check(control.GetCCType() == CC_CCD, "SetCCType rejects values outside the CC types");

	BasisGroup basis;
	basis.SetBasis(static_cast<short>(GAMESS_BS_BC));
	Check(basis.SetBasis(static_cast<short>(NumGAMESSBasisSetsItem)) == -1 &&
			  basis.GetBasis() == GAMESS_BS_BC,
		  "SetBasis rejects NumGAMESSBasisSetsItem");
	basis.SetECPPotential(static_cast<short>(GAMESS_BS_ECP_MCP));
	Check(basis.SetECPPotential(static_cast<short>(NumGAMESSBSECPItems)) == -1 &&
			  basis.GetECPPotential() == GAMESS_BS_ECP_MCP,
		  "SetECPPotential rejects NumGAMESSBSECPItems");

	DataGroup data;
	data.SetPointGroup(GAMESS_O);
	Check(data.SetPointGroup(NumberGAMESSPointGroups) == -1 && data.GetPointGroup() == GAMESS_O,
		  "SetPointGroup rejects NumberGAMESSPointGroups");

	StatPtGroup opt;
	opt.SetMethod(static_cast<short>(StatPt_OptMethod_ConOpt));
	opt.SetMethod(static_cast<short>(NumberStatPtOptMethods));
	Check(opt.GetMethod() == StatPt_OptMethod_ConOpt, "SetMethod rejects NumberStatPtOptMethods");
}

} // namespace

int main() {
	CheckModeFollow();
	CheckEnumRanges();
	std::printf("%d failures\n", gFailures);
	return gFailures == 0 ? 0 : 1;
}
