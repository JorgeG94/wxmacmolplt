/*
 * Defects of the GAMESS input options that a deck reference does not state on
 * its own: what the setters store. Core library only.
 *
 * Usage: core_deck_defects_test
 */

#include "Globals.h"
#include "InputData.h"
#include "MyTypes.h"
#include "XML.hpp"
#include "CML.h"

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

/// A method name is matched whole: CCSD(T) and EOM-CCSD are not CCSD, SFCIS is not CIS.
void CheckMethodNames() {
	for (int i = 1; i < EnumValue(CCRunType::NumCCTypes); i++) {
		const CCRunType type = static_cast<CCRunType>(i);
		const std::string name = ControlGroup::GetGAMESSCCType(type);
		ControlGroup control;
		control.SetCCType(name);
		Check(control.GetCCType() == type, "SetCCType reads " + name);
	}
	for (int i = 1; i < EnumValue(CIRunType::NumCITypes); i++) {
		const CIRunType type = static_cast<CIRunType>(i);
		ControlGroup control;
		const std::string name = control.GetCIType(type);
		control.SetCIType(name);
		Check(control.GetCIType() == type, "SetCIType reads " + name);
	}
	ControlGroup control;
	control.SetCCType("ccsd(t)");
	Check(control.GetCCType() == CCRunType::CC_CCSDT, "SetCCType ignores case");
	ControlGroup unknown;
	unknown.SetCCType("CCSD3A");
	unknown.SetCIType("CISD");
	Check(unknown.GetCCType() == CCRunType::CC_None && unknown.GetCIType() == CIRunType::CI_None,
		  "names that only contain a known one are not taken for it");
}

/// Setters given an enum value outside its range keep what they had.
void CheckEnumRanges() {
	ControlGroup control;
	control.SetRunType(TypeOfRun::NACMERun);
	control.SetRunType(TypeOfRun::NumGAMESSRunTypes);
	Check(control.GetRunType() == TypeOfRun::NACMERun, "SetRunType rejects NumGAMESSRunTypes");
	control.SetSCFType(GAMESS_SCFType::GAMESS_RHF);
	Check(control.SetSCFType("invalid") == GAMESS_SCFType::GAMESS_Invalid_SCFType &&
			  control.GetSCFType() == GAMESS_SCFType::GAMESS_RHF,
		  "SetSCFType rejects the text \"invalid\"");
	control.SetCIType(CIRunType::CI_CIS);
	control.SetCIType(CIRunType::NumCITypes);
	control.SetCIType(static_cast<CIRunType>(-1));
	Check(control.GetCIType() == CIRunType::CI_CIS,
		  "SetCIType rejects values outside the CI types");
	control.SetCIType(CIRunType::CI_None);
	control.SetCCType(CCRunType::CC_CCD);
	control.SetCCType(CCRunType::NumCCTypes);
	control.SetCCType(static_cast<CCRunType>(-1));
	Check(control.GetCCType() == CCRunType::CC_CCD,
		  "SetCCType rejects values outside the CC types");

	BasisGroup basis;
	basis.SetBasis(static_cast<short>(GAMESS_BasisSet::GAMESS_BS_BC));
	Check(basis.SetBasis(static_cast<short>(GAMESS_BasisSet::NumGAMESSBasisSetsItem)) == -1 &&
			  basis.GetBasis() == EnumValue(GAMESS_BasisSet::GAMESS_BS_BC),
		  "SetBasis rejects NumGAMESSBasisSetsItem");
	basis.SetECPPotential(static_cast<short>(GAMESS_BS_ECPotential::GAMESS_BS_ECP_MCP));
	Check(basis.SetECPPotential(static_cast<short>(GAMESS_BS_ECPotential::NumGAMESSBSECPItems)) ==
				  -1 &&
			  basis.GetECPPotential() == EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_MCP),
		  "SetECPPotential rejects NumGAMESSBSECPItems");

	DataGroup data;
	data.SetPointGroup(GAMESSPointGroup::GAMESS_O);
	Check(data.SetPointGroup(GAMESSPointGroup::NumberGAMESSPointGroups) == -1 &&
			  data.GetPointGroup() == GAMESSPointGroup::GAMESS_O,
		  "SetPointGroup rejects NumberGAMESSPointGroups");
	data.SetPointGroup("c3v extra");
	Check(data.GetPointGroup() == GAMESSPointGroup::GAMESS_O,
		  "SetPointGroup rejects text after the name");
	data.SetPointGroup("c3v");
	Check(data.GetPointGroup() == GAMESSPointGroup::GAMESS_CNV && data.GetPointGroupOrder() == 3,
		  "SetPointGroup reads the order of a lower case name");
	//the third character of an S name holds the order: here there is none
	Check(data.SetPointGroup("s2") == 0 && data.GetPointGroup() == GAMESSPointGroup::GAMESS_CNV,
		  "SetPointGroup rejects a two character S name");
	Check(data.SetTitle("  \t ") == 0 && data.SetTitle("") == 0, "SetTitle of blank text");
	Check(data.SetTitle(" one\ntwo ") == 3 && std::string(data.GetTitle()) == "one",
		  "SetTitle keeps the first line without surrounding blanks");

	StatPtGroup opt;
	opt.SetMethod(static_cast<short>(OptMethod::StatPt_OptMethod_ConOpt));
	opt.SetMethod(static_cast<short>(OptMethod::NumberStatPtOptMethods));
	Check(opt.GetMethod() == EnumValue(OptMethod::StatPt_OptMethod_ConOpt),
		  "SetMethod rejects NumberStatPtOptMethods");
}

/// The atoms of a fragment definition: the COORDINATES section of a $FRAGNAME
/// group, closed by STOP, with other sections after it.
void CheckFragmentAtoms() {
	const std::string head = " $NAMED\n a fragment\n COORDINATES (BOHR)\n"
							 "A01O1 0.0 0.0 0.0 16.0 8.0\n"
							 "A02H2 0.0 1.4 1.1 1.0 1.0\n"
							 "A03H3 0.0 -1.4 1.1 1.0 1.0\n";
	const std::string tail = " STOP\n MONOPOLES\nA01O1 -8.0 8.0\n STOP\n $END\n";
	const std::string midpoint = "BO21 0.0 0.7 0.5 0.0 0.0\n";
	for (const std::string & text : {head + tail, head + midpoint + tail}) {
		const char * which = text == head + tail ? "ended by STOP" : "ended by a midpoint";
		try {
			const EFrag fragment(text);
			Check(fragment.GetAtoms().size() == 3 && fragment.GetAtoms()[2].GetLabel() == "A03H3" &&
					  fragment.GetAtoms()[2].GetAtomicNumber() == 1,
				  std::string("three atoms, ") + which);
		} catch (...) {
			Check(false, std::string("reading the definition throws, atoms ") + which);
		}
	}
}

/// The vector source of $GUESS=MOREAD for a frame with a given number of
/// orbital sets. A negative source can only come from a file.
void CheckEffectiveVecSource() {
	struct Case {
		int stored;
		std::size_t sets;
		short expected;
	};
	const Case cases[] = {
		{0, 3, 2},     {-3, 3, 2}, {1, 3, 1},  {2, 3, 2}, {4, 3, 4}, {5, 3, 2},
		{32767, 3, 2}, {0, 0, 1},  {-3, 0, 1}, {1, 0, 1}, {2, 0, 1}, {32767, 0, 1},
	};
	for (const Case & c : cases) {
		GuessGroup guess;
		XMLElement xml("GuessGroup");
		xml.addChildElement(CML_convert(MMP_IOGGVecSource), std::to_string(c.stored).c_str());
		guess.ReadXML(&xml);
		const std::string which =
			"source " + std::to_string(c.stored) + ", " + std::to_string(c.sets) + " sets";
		Check(guess.GetVecSource() == c.stored, which + ": stored as read");
		Check(guess.EffectiveVecSource(c.sets) == c.expected, which);
	}
}

} // namespace

int main() {
	CheckModeFollow();
	CheckMethodNames();
	CheckEnumRanges();
	CheckFragmentAtoms();
	CheckEffectiveVecSource();
	std::printf("%d failures\n", gFailures);
	return gFailures == 0 ? 0 : 1;
}
