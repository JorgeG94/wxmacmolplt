/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	InputGroupsSystemBasis.cpp

	SystemGroup and BasisGroup: $SYSTEM and $BASIS groups, XML and deck output
	Split out of InputData.cpp; the code is unchanged.
*/

#include "Globals.h"
#include "InputData.h"
#include "InputDataKeywords.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "myFiles.h"
#include "GlobalExceptions.h"
#include "BasisSet.h"
#include "Internals.h"
#include "Prefs.h"
#include <ctype.h>
#include <stdio.h>
#include <string.h>
#include "XML.hpp"
#include "CML.h"
#include "StringFormat.h"
#include <cctype>
#include <sstream>


		//SystemGroup member functions
long SystemGroup::SetTimeLimit(long NewTime) {
	if (NewTime >= 0) TimeLimit = NewTime;
	return TimeLimit;
}
const char * MemoryUnitToText(const MemoryUnit & mu) {
	switch (mu) {
		case MemoryUnit::wordsUnit:
			return "words";
		case MemoryUnit::bytesUnit:
			return "bytes";
		case MemoryUnit::megaWordsUnit:
			return "Mwords";
		case MemoryUnit::megaBytesUnit:
			return "MB";
		case MemoryUnit::gigaWordsUnit:
			return "Gwords";
		case MemoryUnit::gigaBytesUnit:
			return "GB";
		default:
			LogMessage("Attempt to convert invalid memory unit");
	}
	return "invalid";
}
bool TextToMemoryUnit(const char * t, MemoryUnit & mu) {
	if (!t || !*t) return false;
	for (int i = (int)MemoryUnit::wordsUnit; i != (int)MemoryUnit::NumberMemoryUnits; ++i) {
		if (strcasecmp(t, MemoryUnitToText((MemoryUnit) i)) == 0) {
			mu = (MemoryUnit) i;
			return true;
		}
	}
	return false;
}
const char * TimeUnitToText(const TimeUnit & tu) {
	switch (tu) {
		case TimeUnit::secondUnit:
			return "sec";
		case TimeUnit::minuteUnit:
			return "min";
		case TimeUnit::hourUnit:
			return "hr";
		case TimeUnit::dayUnit:
			return "days";
		case TimeUnit::weekUnit:
			return "weeks";
		case TimeUnit::yearUnit:
			return "years";
		case TimeUnit::milleniaUnit:
			return "millenia";
		default:
			LogMessage("Attempt to convert invalid time unit");
	}
	return "invalid";
}
bool TextToTimeUnit(const char * t, TimeUnit & tu) {
	if (!t || !*t) return false;
	for (int i = (int)TimeUnit::secondUnit; i != (int)TimeUnit::NumberTimeUnits; ++i) {
		if (strcasecmp(t, TimeUnitToText((TimeUnit) i)) == 0) {
			tu = (TimeUnit) i;
			return true;
		}
	}
	return false;
}
TimeUnit SystemGroup::SetTimeUnits(TimeUnit NewUnits) {
	if ((NewUnits >= TimeUnit::secondUnit) && (NewUnits < TimeUnit::NumberTimeUnits))
		TimeUnits = NewUnits;
	return TimeUnits;
}
float SystemGroup::GetConvertedTime(void) const {
	float result, factor=1.0f;

	if (TimeLimit) result = TimeLimit;
	else result = 525600.0f;

	switch (TimeUnits) {
		case TimeUnit::milleniaUnit:
			factor = 1.0/1000.0;
		[[fallthrough]];
		case TimeUnit::yearUnit:
			factor *= 1/52.0;
		[[fallthrough]];
		case TimeUnit::weekUnit:
			factor *= 1/7.0;
		[[fallthrough]];
		case TimeUnit::dayUnit:
			factor *= 1/24.0;
		[[fallthrough]];
		case TimeUnit::hourUnit:
			factor *= 1/60.0;
		[[fallthrough]];
		case TimeUnit::minuteUnit:
			break;
		case TimeUnit::secondUnit:
			factor = 60.0f;
		break;
		default:
			LogMessage("Attempt to use Convert invalid time unit");
	}
	result *= factor;
	return result;
}
long SystemGroup::SetConvertedTime(float NewTime) {
	long	result=-1, factor = 1;

	switch (TimeUnits) {
		case TimeUnit::milleniaUnit:
			factor = 1000;
		[[fallthrough]];
		case TimeUnit::yearUnit:
			factor *= 52;
		[[fallthrough]];
		case TimeUnit::weekUnit:
			factor *= 7;
		[[fallthrough]];
		case TimeUnit::dayUnit:
			factor *= 24;
		[[fallthrough]];
		case TimeUnit::hourUnit:
			factor *= 60;
		[[fallthrough]];
		case TimeUnit::minuteUnit:
			result = (long)(NewTime * factor);
		break;
		case TimeUnit::secondUnit:
			result = (long)(NewTime/60.0);
		break;
		default:
			LogMessage("Attempt to set time with invalid unit");
	}
	if (result >= 0) TimeLimit = result;
	return TimeLimit;
}
double SystemGroup::SetMemory(double NewMemory) {
	if (NewMemory > 0.0) Memory = NewMemory;
	return Memory;
}
MemoryUnit SystemGroup::SetMemUnits(MemoryUnit NewUnits) {
	if ((NewUnits >= MemoryUnit::wordsUnit) && (NewUnits < MemoryUnit::NumberMemoryUnits))
		MemUnits = NewUnits;
	return MemUnits;
}
double SystemGroup::GetConvertedMem(void) const {
	double result, factor=1.0;

	if (Memory) result = Memory;
	else result = 1000000;

	switch (MemUnits) {
		case MemoryUnit::wordsUnit:
			factor = 1.0;
			break;
		case MemoryUnit::bytesUnit:
			factor = 8.0;
		break;
		case MemoryUnit::megaWordsUnit:
			factor = 1.0/1000000.0;
		break;
		case MemoryUnit::megaBytesUnit:
			factor = 8.0/(1024*1024);
		break;
		case MemoryUnit::gigaWordsUnit:
			factor = 1.0/1000000000.0;
		break;
		case MemoryUnit::gigaBytesUnit:
			factor = 8.0/(1024*1024*1024);
		break;
		default:
			LogMessage("Attempt to convert memory with invalid unit");
	}
	result *= factor;
	return result;
}
double SystemGroup::SetConvertedMem(double NewMem) {
	double	result=-1, factor = 1;

	switch (MemUnits) {
		case MemoryUnit::gigaBytesUnit:
			factor *= 1024;
		[[fallthrough]];
		case MemoryUnit::megaBytesUnit:
			factor *= 1024*1024;
		[[fallthrough]];
		case MemoryUnit::bytesUnit:
			result = (long)(factor*NewMem/8.0);
		break;
		case MemoryUnit::gigaWordsUnit:
			factor *= 1000;
		[[fallthrough]];
		case MemoryUnit::megaWordsUnit:
			factor *= 1000000;
		[[fallthrough]];
		case MemoryUnit::wordsUnit:
			result = (long)(factor*NewMem);
		break;
		default:
			LogMessage("Attempt to set memory with invalid unit");
	}
	if (result >= 0) Memory = result;
	return Memory;
}
double SystemGroup::SetMemDDI(double NewMemory) {
	if (NewMemory >= 0.0) MemDDI = NewMemory;
	return Memory;
}
MemoryUnit SystemGroup::SetMemDDIUnits(MemoryUnit NewUnits) {
	if ((NewUnits >= MemoryUnit::megaWordsUnit) && (NewUnits < MemoryUnit::NumberMemoryUnits))
		MemDDIUnits = NewUnits;
	return MemDDIUnits;
}
double SystemGroup::GetConvertedMemDDI(void) const {
	double result, factor=1.0;
	
	result = MemDDI;	//memDDI is stored in MW
	
	switch (MemDDIUnits) {
		case MemoryUnit::megaWordsUnit:
			factor = 1.0;
			break;
		case MemoryUnit::megaBytesUnit:
			factor = 8.0;
			break;
		case MemoryUnit::gigaWordsUnit:
			factor = 1.0/1000.0;
			break;
		case MemoryUnit::gigaBytesUnit:
			factor = 8.0/(1000.0);
			break;
		default:
			LogMessage("Unhandled memory unit in GetConvertedMemDDI");
	}
	result *= factor;
	return result;
}
double SystemGroup::SetConvertedMemDDI(double NewMem) {
	double	result, factor = 1;
	
	switch (MemDDIUnits) {
		case MemoryUnit::megaWordsUnit:
			factor = 1.0;
			break;
		case MemoryUnit::megaBytesUnit:
			factor = 1.0/8.0;
			break;
		case MemoryUnit::gigaWordsUnit:
			factor = 1000.0;
			break;
		case MemoryUnit::gigaBytesUnit:
			factor = 1000.0/8.0;
			break;
		default:
			LogMessage("Unhandled memory unit in SetConvertedMemDDI");
	}
	result = NewMem*factor;
	if (result >= 0) MemDDI = result;
	return MemDDI;
}

char SystemGroup::SetDiag(char NewMethod) {
	if ((NewMethod>=0)&&(NewMethod<4)) KDiag = NewMethod;
	return KDiag;
}
bool SystemGroup::SetCoreFlag(bool State) {
	if (Flags & 1) Flags --;
	if (State) Flags ++;
	return GetCoreFlag();
}
bool SystemGroup::SetBalanceType(bool Type) {
	if (Flags & 2) Flags -= 2;
	if (Type) Flags += 2;
	return GetBalanceType();
}
bool SystemGroup::SetXDR(bool State) {
	if (Flags & 4) Flags -= 4;
	if (State) Flags += 4;
	return GetXDR();
}
bool SystemGroup::SetParallel(bool State) {
	if (Flags & 8) Flags -= 8;
	if (State) Flags += 8;
	return GetParallel();
}
SystemGroup::SystemGroup(void) {
	InitData();
}
void SystemGroup::InitData(void) {
	TimeLimit = 0;
	Memory = 0.0;
	MemDDI = 0.0;
	KDiag = 0;
	TimeUnits = TimeUnit::minuteUnit;
	MemUnits = MemoryUnit::wordsUnit;
	MemDDIUnits = MemoryUnit::megaWordsUnit;
	Flags = 0;
}
void SystemGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOSystemGroupElement));
	if (TimeLimit) {
		snprintf(line, kMaxLineLength, "%f", GetConvertedTime());
		XMLElement * t = Ele->addChildElement(CML_convert(MMP_IOSGTimeLimit), line);
		t->addAttribute(CML_convert(MMP_IOSGTimeUnits), TimeUnitToText(TimeUnits));
	}
	if (Memory) {
		snprintf(line, kMaxLineLength, "%lf", GetConvertedMem());
		XMLElement * t = Ele->addChildElement(CML_convert(MMP_IOSGMemory), line);
		t->addAttribute(CML_convert(MMP_IOSGMemoryUnits), MemoryUnitToText(MemUnits));
	}
	if (MemDDI) {
		snprintf(line, kMaxLineLength, "%lf", GetConvertedMemDDI());
		XMLElement * t = Ele->addChildElement(CML_convert(MMP_IOSGMemDDI), line);
		t->addAttribute(CML_convert(MMP_IOSGMemoryUnits), MemoryUnitToText(MemDDIUnits));
	}
	if (KDiag) {
		snprintf(line, kMaxLineLength, "%d", KDiag);
		Ele->addChildElement(CML_convert(MMP_IOSGKDiag), line);
	}
	if (GetParallel()) Ele->addChildElement(CML_convert(MMP_IOSGParallel), trueXML);
	if (GetCoreFlag()) Ele->addChildElement(CML_convert(MMP_IOSGCoreFlag), trueXML);
	if (GetBalanceType()) Ele->addChildElement(CML_convert(MMP_IOSGBalanceType), trueXML);
	if (GetXDR()) Ele->addChildElement(CML_convert(MMP_IOSGXDR), trueXML);
}
void SystemGroup::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOSystemGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IOSGTimeLimit:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							const char * u = child->getAttributeValue(CML_convert(MMP_IOSGTimeUnits));
							if (u) {
								TimeUnit t;
								if (TextToTimeUnit(u, t)) SetTimeUnits(t);
							}
							SetConvertedTime(temp);
						}
					}
						break;
					case MMP_IOSGMemory:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							const char * u = child->getAttributeValue(CML_convert(MMP_IOSGMemoryUnits));
							if (u) {
								MemoryUnit t;
								if (TextToMemoryUnit(u, t)) SetMemUnits(t);
							}
							SetConvertedMem(temp);
						}
					}
						break;
					case MMP_IOSGKDiag:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetDiag(temp);
						}
					}
						break;
					case MMP_IOSGCoreFlag:
						if (child->getBoolValue(tb))
							SetCoreFlag(tb);
						break;
					case MMP_IOSGBalanceType:
						if (child->getBoolValue(tb))
							SetBalanceType(tb);
						break;
					case MMP_IOSGXDR:
						if (child->getBoolValue(tb))
							SetXDR(tb);
						break;
					case MMP_IOSGMemDDI:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							const char * u = child->getAttributeValue(CML_convert(MMP_IOSGMemoryUnits));
							if (u) {
								MemoryUnit t;
								if (TextToMemoryUnit(u, t)) SetMemDDIUnits(t);
							}
							SetConvertedMemDDI(temp);
						}
					}
						break;
					case MMP_IOSGParallel:
						if (child->getBoolValue(tb))
							SetParallel(tb);
						break;
					default:
					{
						LogMessage("Unknown system group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
void SystemGroup::WriteToFile(BufferFile *File) {
	using namespace mmp::deck;
	static const Keyword<SystemGroup> keywords[] = {
		{"TIMLIM", [](const SystemGroup & s) { return Int(s.TimeLimit ? s.TimeLimit : 600); }},
		{"MEMORY",
		 [](const SystemGroup & s) { return s.Memory ? Int((long)s.Memory) : std::nullopt; }},
		{"MEMDDI",
		 [](const SystemGroup & s) { return s.MemDDI ? Int((long)s.MemDDI) : std::nullopt; }},
		{"PARALL", [](const SystemGroup & s) { return Flag(s.GetParallel()); }},
		{"KDIAG", [](const SystemGroup & s) { return NonZero(s.KDiag); }},
		{"COREFL", [](const SystemGroup & s) { return Flag(s.GetCoreFlag()); }},
		{"BALTYP", [](const SystemGroup & s) { return Flag(s.GetBalanceType(), "NXTVAL"); }},
		{"XDR", [](const SystemGroup & s) { return Flag(s.GetXDR()); }},
	};
	File->WriteLine(" $SYSTEM ", false);
	WriteKeywords(File, keywords, *this);
	File->WriteLine("$END", true);
}
		//BasisGroup member functions
BasisGroup::BasisGroup(void) {
	InitData();
}
void BasisGroup::InitData(void) {
	Split2[0]=Split2[1]=0.0f;
	Split3[0]=Split3[1]=Split3[2]=0.0f;
	Basis=NumGauss=NumHeavyFuncs=NumPFuncs=ECPPotential=0;
	Polar = GAMESS_BS_Polarization::GAMESS_BS_No_Polarization;
	Flags = 0;
}
const char * BasisGroup::GAMESSBasisSetToText(GAMESS_BasisSet bs) {
	switch (bs) {
		case GAMESS_BasisSet::GAMESS_BS_None:
			break; //Let this one fall through and return invalid
		case GAMESS_BasisSet::GAMESS_BS_MINI:
			return "MINI";
		case GAMESS_BasisSet::GAMESS_BS_MIDI:
			return "MIDI";
		case GAMESS_BasisSet::GAMESS_BS_STO:
			return "STO";
		case GAMESS_BasisSet::GAMESS_BS_N21:
			return "N21";
		case GAMESS_BasisSet::GAMESS_BS_N31:
			return "N31";
		case GAMESS_BasisSet::GAMESS_BS_N311:
			return "N311";
		case GAMESS_BasisSet::GAMESS_BS_DZV:
			return "DZV";
		case GAMESS_BasisSet::GAMESS_BS_DH:
			return "DH";
		case GAMESS_BasisSet::GAMESS_BS_BC:
			return "BC";
		case GAMESS_BasisSet::GAMESS_BS_TZV:
			return "TZV";
		case GAMESS_BasisSet::GAMESS_BS_MC:
			return "MC";
		case GAMESS_BasisSet::GAMESS_BS_CC_PVDZ:
			return "CCD";
		case GAMESS_BasisSet::GAMESS_BS_CC_PVTZ:
			return "CCT";
		case GAMESS_BasisSet::GAMESS_BS_CC_PVQZ:
			return "CCQ";
		case GAMESS_BasisSet::GAMESS_BS_CC_PV5Z:
			return "CC5";
		case GAMESS_BasisSet::GAMESS_BS_CC_PV6Z:
			return "CC6";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PVDZ:
			return "ACCD";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PVTZ:
			return "ACCT";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PVQZ:
			return "ACCQ";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PV5Z:
			return "ACC5";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PV6Z:
			return "ACC6";
		case GAMESS_BasisSet::GAMESS_BS_CC_PCVDZ:
			return "CCDC";
		case GAMESS_BasisSet::GAMESS_BS_CC_PCVTZ:
			return "CCTC";
		case GAMESS_BasisSet::GAMESS_BS_CC_PCVQZ:
			return "CCQC";
		case GAMESS_BasisSet::GAMESS_BS_CC_PCV5Z:
			return "CC5C";
		case GAMESS_BasisSet::GAMESS_BS_CC_PCV6Z:
			return "CC6C";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PCVDZ:
			return "ACCDC";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PCVTZ:
			return "ACCTC";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PCVQZ:
			return "ACCQC";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PCV5Z:
			return "ACC5C";
		case GAMESS_BasisSet::GAMESS_BS_AUG_CC_PCV6Z:
			return "ACC6C";
		case GAMESS_BasisSet::GAMESS_BS_PC0:
			return "PC0";
		case GAMESS_BasisSet::GAMESS_BS_PC1:
			return "PC1";
		case GAMESS_BasisSet::GAMESS_BS_PC2:
			return "PC2";
		case GAMESS_BasisSet::GAMESS_BS_PC3:
			return "PC3";
		case GAMESS_BasisSet::GAMESS_BS_PC4:
			return "PC4";
		case GAMESS_BasisSet::GAMESS_BS_APC0:
			return "APC0";
		case GAMESS_BasisSet::GAMESS_BS_APC1:
			return "APC1";
		case GAMESS_BasisSet::GAMESS_BS_APC2:
			return "APC2";
		case GAMESS_BasisSet::GAMESS_BS_APC3:
			return "APC3";
		case GAMESS_BasisSet::GAMESS_BS_APC4:
			return "APC4";
		case GAMESS_BasisSet::GAMESS_BW_SPK_DZP:
			return "SPK-DZP";
		case GAMESS_BasisSet::GAMESS_BW_SPK_TZP:
			return "SPK-TZP";
		case GAMESS_BasisSet::GAMESS_BW_SPK_QZP:
			return "SPK-QZP";
		case GAMESS_BasisSet::GAMESS_BW_SPK_ADZP:
			return "SPK-ADZP";
		case GAMESS_BasisSet::GAMESS_BW_SPK_ATZP:
			return "SPK-ATZP";
		case GAMESS_BasisSet::GAMESS_BW_SPK_AQZP:
			return "SPK-AQZP";
		case GAMESS_BasisSet::GAMESS_BW_SPKRDZP:
			return "SPKRDZP";
		case GAMESS_BasisSet::GAMESS_BW_SPKRTZP:
			return "SPKRTZP";
		case GAMESS_BasisSet::GAMESS_BW_SPKRQZP:
			return "SPKRQZP";
		case GAMESS_BasisSet::GAMESS_BW_SPKRADZP:
			return "SPKRADZP";
		case GAMESS_BasisSet::GAMESS_BW_SPKRATZP:
			return "SPKRATZP";
		case GAMESS_BasisSet::GAMESS_BW_SPKRAQZP:
			return "SPKRAQZP";
		case GAMESS_BasisSet::GAMESS_BW_KTZV:
			return "KTZV";
		case GAMESS_BasisSet::GAMESS_BW_KTZVP:
			return "KTZVP";
		case GAMESS_BasisSet::GAMESS_BW_KTZVPP:
			return "KTZVPP";

		case GAMESS_BasisSet::GAMESS_BS_SBKJC:
			return "SBKJC";
		case GAMESS_BasisSet::GAMESS_BS_HW:
			return "HW";
		case GAMESS_BasisSet::GAMESS_BS_MCP_DZP:
			return "MCP-DZP";
		case GAMESS_BasisSet::GAMESS_BS_MCP_TZP:
			return "MCP-TZP";
		case GAMESS_BasisSet::GAMESS_BS_MCP_QZP:
			return "MCP-QZP";
		case GAMESS_BasisSet::GAMESS_BS_MCP_ATZP:
			return "MCP-ATZP";
		case GAMESS_BasisSet::GAMESS_BS_MCP_AQZP:
			return "MCP-AQZP";
		case GAMESS_BasisSet::GAMESS_BS_MCPCDZP:
			return "MCPCDZP";
		case GAMESS_BasisSet::GAMESS_BS_MCPCTZP:
			return "MCPCTZP";
		case GAMESS_BasisSet::GAMESS_BS_MCPCQZP:
			return "MCPCQZP";
		case GAMESS_BasisSet::GAMESS_BS_MCPACDZP:
			return "MCPACDZP";
		case GAMESS_BasisSet::GAMESS_BS_MCPACTZP:
			return "MCPACTZP";
		case GAMESS_BasisSet::GAMESS_BS_MCPACQZP:
			return "MCPACQZP";
		case GAMESS_BasisSet::GAMESS_BS_IMCP_SR1:
			return "IMCP-SR1";
		case GAMESS_BasisSet::GAMESS_BS_IMCP_SR2:
			return "IMCP-SR2";
		case GAMESS_BasisSet::GAMESS_BS_IMCP_NR1:
			return "IMCP-NR1";
		case GAMESS_BasisSet::GAMESS_BS_IMCP_NR2:
			return "IMCP-NR2";
		case GAMESS_BasisSet::GAMESS_BS_ZFK3_DK3:
			return "ZFK3-DK3";
		case GAMESS_BasisSet::GAMESS_BS_ZFK4_DK3:
			return "ZFK4-DK3";
		case GAMESS_BasisSet::GAMESS_BS_ZFK5_DK3:
			return "ZFK5-DK3";
		case GAMESS_BasisSet::GAMESS_BS_ZFK3LDK3:
			return "ZFK3LDK3";
		case GAMESS_BasisSet::GAMESS_BS_ZFK4LDK3:
			return "ZFK4LDK3";
		case GAMESS_BasisSet::GAMESS_BS_ZFK5LDK3:
			return "ZFK5LDK3";

		case GAMESS_BasisSet::GAMESS_BS_MNDO:
			return "MNDO";
		case GAMESS_BasisSet::GAMESS_BS_AM1:
			return "AM1";
		case GAMESS_BasisSet::GAMESS_BS_PM3:
			return "PM3";
		case GAMESS_BasisSet::GAMESS_BS_RM1:
			return "RM1";
		default:
			LogMessage("Unknown basis set encountered in GAMESSBasisSetToText");
	}
	return "invalid";
}
short BasisGroup::SetBasis(std::string_view BasisText) {
	short NewBasis = -1;

	for (int i = EnumValue(GAMESS_BasisSet::GAMESS_BS_None);
		 i < EnumValue(GAMESS_BasisSet::NumGAMESSBasisSetsItem); i++) {
		if (mmp::deck::IsKeyword(BasisText, GAMESSBasisSetToText((GAMESS_BasisSet)i))) {
			NewBasis = i;
			break;
		}
	}
	if (NewBasis<0) return -1;

	Basis = NewBasis;
	return Basis;
}
short BasisGroup::SetBasis(short NewBasis) {
	if ((NewBasis < -1) || (NewBasis >= EnumValue(GAMESS_BasisSet::NumGAMESSBasisSetsItem)))
		return -1;

	Basis = NewBasis;
	return Basis;
}
const char * BasisGroup::GetBasisText(void) const {
	short temp = Basis;
	if (temp <= 0) temp = 1;

	return GAMESSBasisSetToText((GAMESS_BasisSet) temp);
}
short BasisGroup::GetBasis(void) const {
	return Basis;
}
short BasisGroup::SetNumGauss(short NewNumGauss) {
	if ((NewNumGauss<0)||(NewNumGauss>6)) return -1;
	if ((Basis==4)&&(NewNumGauss!=3)&&(NewNumGauss!=6)) return -1;
	if ((Basis==5)&&(NewNumGauss<4)) return -1;
	if ((Basis==6)&&(NewNumGauss!=6)) return -1;

	NumGauss = NewNumGauss;
	return NumGauss;
}
short BasisGroup::GetNumGauss(void) const {
	return NumGauss;
}
short BasisGroup::SetNumDFuncs(short NewNum) {
	if (NewNum > 3) return -1;

	NumHeavyFuncs = NewNum + (NumHeavyFuncs & 0xF0);
	return (NumHeavyFuncs & 0x0F);
}
short BasisGroup::GetNumDFuncs(void) const {
	return (NumHeavyFuncs & 0x0F);
}
short BasisGroup::SetNumFFuncs(short NewNum) {
	if (NewNum > 3) return -1;

	NumHeavyFuncs = (NewNum<<4) + (NumHeavyFuncs & 0x0F);
	return ((NumHeavyFuncs & 0xF0)>>4);
}
short BasisGroup::GetNumFFuncs(void) const {
	return ((NumHeavyFuncs & 0xF0)>>4);
}
short BasisGroup::SetNumPFuncs(short NewNum) {
	if (NewNum > 3) return -1;

	NumPFuncs = NewNum;
	return NumPFuncs;
}
short BasisGroup::GetNumPFuncs(void) const {
	return NumPFuncs;
}
short BasisGroup::SetDiffuseSP(bool state) {
	if (state && (!(Flags & 1))) Flags += 1;
	else if (!state && (Flags & 1)) Flags -= 1;

	return state;
}
short BasisGroup::SetDiffuseS(bool state) {
	if (state && (!(Flags & 2))) Flags += 2;
	else if (!state && (Flags & 2)) Flags -= 2;

	return state;
}
GAMESS_BS_Polarization BasisGroup::SetPolar(GAMESS_BS_Polarization NewPolar) {
	if ((NewPolar >= GAMESS_BS_Polarization::GAMESS_BS_No_Polarization) &&
		(NewPolar < GAMESS_BS_Polarization::NumGAMESSBSPolarItems)) {
		Polar = NewPolar;
	}
	return Polar;
}
GAMESS_BS_Polarization BasisGroup::SetPolar(std::string_view PolarText) {
	GAMESS_BS_Polarization NewPolar = GAMESS_BS_Polarization::GAMESS_BS_Invalid_Polar;

	for (int i = EnumValue(GAMESS_BS_Polarization::GAMESS_BS_No_Polarization);
		 i < EnumValue(GAMESS_BS_Polarization::NumGAMESSBSPolarItems); i++) {
		if (mmp::deck::IsKeyword(PolarText, PolarToText((GAMESS_BS_Polarization)i))) {
			NewPolar = (GAMESS_BS_Polarization) i;
			break;
		}
	}
	if (NewPolar ==
		GAMESS_BS_Polarization::GAMESS_BS_Invalid_Polar) { //test against the old POPLE flag
		if (mmp::deck::IsKeyword(PolarText,
								 PolarToText(GAMESS_BS_Polarization::GAMESS_BS_Pople_Polar))) {
			NewPolar = GAMESS_BS_Polarization::GAMESS_BS_Common_Polar;
		}
	}
	if (NewPolar >= GAMESS_BS_Polarization::GAMESS_BS_No_Polarization) Polar = NewPolar;
	return NewPolar;
}
const char * BasisGroup::PolarToText(GAMESS_BS_Polarization p) {
	switch (p) {
		case GAMESS_BS_Polarization::GAMESS_BS_Pople_Polar: //this is retained to read old output
			return "POPLE";
		case GAMESS_BS_Polarization::GAMESS_BS_No_Polarization:
			return "none";
		case GAMESS_BS_Polarization::GAMESS_BS_Common_Polar:
			return "COMMON";
		case GAMESS_BS_Polarization::GAMESS_BS_PopN31_Polar:
			return "POPN31";
		case GAMESS_BS_Polarization::GAMESS_BS_PopN311_Polar:
			return "POPN311";
		case GAMESS_BS_Polarization::GAMESS_BS_Dunning_Polar:
			return "DUNNING";
		case GAMESS_BS_Polarization::GAMESS_BS_Huzinaga_Polar:
			return "HUZINAGA";
		case GAMESS_BS_Polarization::GAMESS_BS_Hondo7_Polar:
			return "HONDO7";
		default:
			LogMessage("Unknown Polarization option in PolarToText");
	}
	return "invalid";
}
const char * BasisGroup::GAMESSECPToText(GAMESS_BS_ECPotential p) {
	switch (p) {
		case GAMESS_BS_ECPotential::GAMESS_BS_ECP_None:
			return "NONE";
		case GAMESS_BS_ECPotential::GAMESS_BS_ECP_Read:
			return "READ";
		case GAMESS_BS_ECPotential::GAMESS_BS_ECP_SBKJC:
			return "SBKJC";
		case GAMESS_BS_ECPotential::GAMESS_BS_ECP_HW:
			return "HW";
		case GAMESS_BS_ECPotential::GAMESS_BS_ECP_MCP:
			return "MCP";
		default:
			LogMessage("Unknown ECP type in GAMESSECPToText");
	}
	return "invalid";
}
GAMESS_BS_ECPotential BasisGroup::SetECPPotential(std::string_view ECPText) {
	GAMESS_BS_ECPotential NewPot = GAMESS_BS_ECPotential::GAMESS_BS_Invalid_ECP;

	for (int i = EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_None);
		 i < EnumValue(GAMESS_BS_ECPotential::NumGAMESSBSECPItems); i++) {
		if (mmp::deck::IsKeyword(ECPText, GAMESSECPToText((GAMESS_BS_ECPotential)i))) {
			NewPot = (GAMESS_BS_ECPotential) i;
			break;
		}
	}
	if (NewPot ==
		GAMESS_BS_ECPotential::GAMESS_BS_Invalid_ECP) { //test against the old spelling of sbkjc
		if (mmp::deck::IsKeyword(ECPText, "SBK")) {
			NewPot = GAMESS_BS_ECPotential::GAMESS_BS_ECP_SBKJC;
		}
	}
	if (NewPot >= GAMESS_BS_ECPotential::GAMESS_BS_ECP_None) ECPPotential = EnumValue(NewPot);
	return NewPot;
}
short BasisGroup::GetECPPotential(void) const {
	short value = ECPPotential;
	const GAMESS_BasisSet set = static_cast<GAMESS_BasisSet>(Basis);
	if (value <= EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_None)) {
		if (set == GAMESS_BasisSet::GAMESS_BS_SBKJC)
			value = EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_SBKJC);
		if (set == GAMESS_BasisSet::GAMESS_BS_HW)
			value = EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_HW);
		if ((set >= GAMESS_BasisSet::GAMESS_BS_MCP_DZP) &&
			(set <= GAMESS_BasisSet::GAMESS_BS_IMCP_NR2))
			value = EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_MCP);
	}
	return value;
}
const char * BasisGroup::GetECPPotentialText(void) const {
	return GAMESSECPToText((GAMESS_BS_ECPotential) GetECPPotential());
}
short BasisGroup::SetECPPotential(short NewType) {
	if ((NewType < EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_None)) ||
		(NewType >= EnumValue(GAMESS_BS_ECPotential::NumGAMESSBSECPItems)))
		return -1;
	ECPPotential = NewType;
	return ECPPotential;
}
void BasisGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOBasisGroupElement));
	if (GetBasis() != 0) {
		Ele->addChildElement(CML_convert(MMP_IOBGBasisSet), GetBasisText());
	}
	if (NumGauss) {
		snprintf(line, kMaxLineLength, "%d", NumGauss);
		Ele->addChildElement(CML_convert(MMP_IOBGNumGauss), line);
	}
	if (GetNumDFuncs()) {
		snprintf(line, kMaxLineLength, "%d", GetNumDFuncs());
		Ele->addChildElement(CML_convert(MMP_IOBGNumDFuncs), line);
	}
	if (GetNumFFuncs()) {
		snprintf(line, kMaxLineLength, "%d", GetNumFFuncs());
		Ele->addChildElement(CML_convert(MMP_IOBGNumFFuncs), line);
	}
	if (GetNumPFuncs()) {
		snprintf(line, kMaxLineLength, "%d", GetNumPFuncs());
		Ele->addChildElement(CML_convert(MMP_IOBGNumPFuncs), line);
	}
	if (GetPolar() != GAMESS_BS_Polarization::GAMESS_BS_No_Polarization) {
		Ele->addChildElement(CML_convert(MMP_IOBGPolar), GetPolarText());
	}
	if (GetECPPotential() != 0) {
		Ele->addChildElement(CML_convert(MMP_IOBGECPPotential), GetECPPotentialText());
	}
	if (GetDiffuseSP()) Ele->addChildElement(CML_convert(MMP_IOBGDiffuseSP), trueXML);
	if (GetDiffuseS()) Ele->addChildElement(CML_convert(MMP_IOBGDiffuseS), trueXML);
	if (CheckBasis()) Ele->addChildElement(CML_convert(MMP_IOBGDisableBS), trueXML);
}
void BasisGroup::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOBasisGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IOBGBasisSet:
					{
						const char * v = child->getValue();
						if (v) SetBasis(v);
					}
						break;
					case MMP_IOBGNumGauss:
					{
						long temp;
						if (child->getLongValue(temp)) SetNumGauss(temp);
					}
						break;
					case MMP_IOBGNumDFuncs:
					{
						long temp;
						if (child->getLongValue(temp)) SetNumDFuncs(temp);
					}
						break;
					case MMP_IOBGNumFFuncs:
					{
						long temp;
						if (child->getLongValue(temp)) SetNumFFuncs(temp);
					}
						break;
					case MMP_IOBGNumPFuncs:
					{
						long temp;
						if (child->getLongValue(temp)) SetNumPFuncs(temp);
					}
						break;
					case MMP_IOBGPolar:
					{
						const char * v = child->getValue();
						if (v) SetPolar(v);
					}
						break;
					case MMP_IOBGECPPotential:
					{
						const char * v = child->getValue();
						if (v) SetECPPotential(v);
					}
						break;
					case MMP_IOBGDiffuseSP:
						if (child->getBoolValue(tb))
							SetDiffuseSP(tb);
						break;
					case MMP_IOBGDiffuseS:
						if (child->getBoolValue(tb))
							SetDiffuseS(tb);
						break;
					case MMP_IOBGDisableBS:
						if (child->getBoolValue(tb))
							CheckBasis(tb);
						break;
					default:
					{
						LogMessage("Unknown Basis group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
long BasisGroup::WriteToFile(BufferFile *File, MoleculeData * lData) {
	using namespace mmp::deck;
	static const Keyword<BasisGroup> keywords[] = {
		{"GBASIS", [](const BasisGroup & b) { return Text(b.GetBasisText()); }},
		{"NGAUSS", [](const BasisGroup & b) { return NonZero(b.NumGauss); }},
		//polarization functions: heavy atom d and f, light atom p
		{"NDFUNC", [](const BasisGroup & b) { return NonZero(b.GetNumDFuncs()); }},
		{"NFFUNC", [](const BasisGroup & b) { return NonZero(b.GetNumFFuncs()); }},
		{"NPFUNC", [](const BasisGroup & b) { return NonZero(b.NumPFuncs); }},
		{"POLAR",
		 [](const BasisGroup & b) {
			 const bool used = b.Polar != GAMESS_BS_Polarization::GAMESS_BS_No_Polarization &&
							   (b.NumHeavyFuncs || b.NumPFuncs);
			 return used ? Text(b.GetPolarText()) : std::nullopt;
		 }},
		{"DIFFSP", [](const BasisGroup & b) { return Flag(b.GetDiffuseSP()); }},
		{"DIFFS", [](const BasisGroup & b) { return Flag(b.GetDiffuseS()); }},
	};
	//if a general basis set is present don't punch the $Basis group
	if (lData->GetBasisSet() && (GetBasis() == 0)) return 1;

	File->WriteLine(" $BASIS ", false);
	WriteKeywords(File, keywords, *this);
	File->WriteLine("$END", true);
	return 0;
}
