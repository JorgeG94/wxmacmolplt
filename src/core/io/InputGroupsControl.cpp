/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	InputGroupsControl.cpp

	ControlGroup: GAMESS $CONTROL group, XML and deck output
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
#include "StringFormat.h"
#include "XML.hpp"
#include "CML.h"
#include <cctype>
#include <sstream>


	//ControlGroup functions
ControlGroup::ControlGroup(void) {
	Options=0;
	InitControlPaneData();
	InitProgPaneData();
	NPrint=ITol=ICut=0;
}
void ControlGroup::InitControlPaneData(void) {
	ExeType.reset();
	SCFType = GAMESS_SCFType::GAMESSDefaultSCFType;
	MPLevelCIType=MaxIt=Charge=Multiplicity=0;
	Local = GAMESS_Localization::GAMESS_No_Localization;
	RunType = TypeOfRun::InvalidRunType;
	CCType = CCRunType::CC_None;
}
void ControlGroup::InitProgPaneData(void) {
	Friend = FriendType::Friend_None;
	SetMolPlot(false);
	SetPlotOrb(false);
	SetAIMPAC(false);
	SetRPAC(false);
}
GAMESS_SCFType ControlGroup::SetSCFType(GAMESS_SCFType NewSCFType) {
	if ((NewSCFType >= GAMESS_SCFType::GAMESSDefaultSCFType) &&
		(NewSCFType < GAMESS_SCFType::NumGAMESSSCFTypes))
		SCFType = NewSCFType;
	return SCFType;
}
const char * ControlGroup::GAMESSSCFTypeToText(GAMESS_SCFType t) {
	switch (t) {
		case GAMESS_SCFType::GAMESS_RHF:
			return "RHF";
		case GAMESS_SCFType::GAMESS_UHF:
			return "UHF";
		case GAMESS_SCFType::GAMESS_ROHF:
			return "ROHF";
		case GAMESS_SCFType::GAMESS_GVB:
			return "GVB";
		case GAMESS_SCFType::GAMESS_MCSCF:
			return "MCSCF";
		case GAMESS_SCFType::GAMESS_NO_SCF:
			return "NONE";
		default: //Fall through to the invalid
			LogMessage("Attempt to convert invalid GAMESS SCF Type");
	}
	return "invalid";
}
GAMESS_SCFType ControlGroup::SetSCFType(std::string_view SCFText) {
	GAMESS_SCFType temp = GAMESS_SCFType::GAMESS_Invalid_SCFType;
	for (int i = 1; i < EnumValue(GAMESS_SCFType::NumGAMESSSCFTypes); i++) {
		if (mmp::deck::IsKeyword(SCFText, GAMESSSCFTypeToText((GAMESS_SCFType)i))) {
			temp = (GAMESS_SCFType) i;
			break;
		}
	}
	if (temp != GAMESS_SCFType::GAMESS_Invalid_SCFType) SCFType = temp;
	return temp;
}
long ControlGroup::SetMPLevel(short NewMPLevel) {
	if ((NewMPLevel!=0)&&(NewMPLevel!=2)) return -1;

	MPLevelCIType = (MPLevelCIType & 0xFFF0) + NewMPLevel;
	return (MPLevelCIType & 0x0F);
}
short ControlGroup::GetMPLevel(void) const {	//return the appropriate MP value based on SCF and Run types
	short result=-1;
		//MP2 energy and gradients are available for RHF, UHF and ROHF
	if ((SCFType >= GAMESS_SCFType::GAMESSDefaultSCFType) &&
		(SCFType <= GAMESS_SCFType::GAMESS_ROHF))
		result = (MPLevelCIType & 0x0F);
	//MrMP2 energies are also available
	else if ((SCFType == GAMESS_SCFType::GAMESS_MCSCF) && (RunType != TypeOfRun::GradientRun) &&
			 (RunType != TypeOfRun::HessianRun) && (RunType != TypeOfRun::OptimizeRun) &&
			 (RunType != TypeOfRun::SadPointRun) && (RunType != TypeOfRun::IRCRun) &&
			 (RunType != TypeOfRun::GradExtrRun) && (RunType != TypeOfRun::DRCRun))
		result = (MPLevelCIType & 0x0F);
	if (MPLevelCIType & 0xF0) result = -1;	//deactivate MP2 when CI is requested
	if (GetCCType() != CCRunType::CC_None) result = -1;
	if (GetRunType() == TypeOfRun::G3MP2) result = -1;
	return result;
}
CIRunType ControlGroup::SetCIType(CIRunType NewVal) {
	if ((NewVal >= CIRunType::CI_None) && (NewVal < CIRunType::NumCITypes))
		MPLevelCIType = (MPLevelCIType & 0x0F) + (EnumValue(NewVal) << 4);
	return (CIRunType)(MPLevelCIType & 0xF0);
}
CIRunType ControlGroup::GetCIType(void) const {
	short result = ((MPLevelCIType & 0xF0)>>4);
	if (GetSCFType() == GAMESS_SCFType::GAMESS_UHF) result = 0;
	return (CIRunType) result;
};
TypeOfRun ControlGroup::SetRunType(const TypeOfRun & NewRunType) {
	if ((NewRunType <= TypeOfRun::InvalidRunType) || (NewRunType >= TypeOfRun::NumGAMESSRunTypes))
		return TypeOfRun::InvalidRunType;

	RunType = NewRunType;
	return RunType;
}
TypeOfRun ControlGroup::SetRunType(std::string_view RunText) {
	const std::string text(RunText); //LocateKeyWord needs the terminator
	TypeOfRun NewType = TypeOfRun::InvalidRunType;

	for (int i = 1; i < EnumValue(TypeOfRun::NumGAMESSRunTypes); i++) {
		const char * test = GetGAMESSRunText((TypeOfRun)i);
		if (-1 < LocateKeyWord(text.c_str(), test, strlen(test), 9)) {
			NewType = (TypeOfRun)i;
			if (NewType == TypeOfRun::TDHFRun) {
				test = GetGAMESSRunText(TypeOfRun::TDHFXRun);
				if (-1 < LocateKeyWord(text.c_str(), test, strlen(test), 9)) {
					NewType = TypeOfRun::TDHFXRun;
				}
			}
			break;
		}
	}

	if (NewType <= TypeOfRun::InvalidRunType) return TypeOfRun::InvalidRunType;

	RunType = NewType;
	return RunType;
}
const char * ControlGroup::GetGAMESSRunText(const TypeOfRun & r) {
	switch (r) {
		case TypeOfRun::Energy:
			return "ENERGY";
		case TypeOfRun::GradientRun:
			return "GRADIENT";
		case TypeOfRun::HessianRun:
			return "HESSIAN";
		case TypeOfRun::OptimizeRun:
			return "OPTIMIZE";
		case TypeOfRun::TrudgeRun:
			return "TRUDGE";
		case TypeOfRun::SadPointRun:
			return "SADPOINT";
		case TypeOfRun::MinEnergyCrossing:
			return "MEX";
		case TypeOfRun::IRCRun:
			return "IRC";
		case TypeOfRun::MolDynamics:
			return "MD";
		case TypeOfRun::GradExtrRun:
			return "GRADEXTR";
		case TypeOfRun::DRCRun:
			return "DRC";
		case TypeOfRun::SurfaceRun:
			return "SURFACE";
		case TypeOfRun::G3MP2:
			return "G3MP2";
		case TypeOfRun::PropRun:
			return "PROP";
		case TypeOfRun::TransitnRun:
			return "TRANSITN";
		case TypeOfRun::SpinOrbitRun:
			return "SPINORBT";
		case TypeOfRun::FFieldRun:
			return "FFIELD";
		case TypeOfRun::TDHFRun:
			return "TDHF";
		case TypeOfRun::TDHFXRun:
			return "TDHFX";
		case TypeOfRun::GLOBOPRun:
			return "GLOBOP";
		case TypeOfRun::VSCFRun:
			return "VSCF";
		case TypeOfRun::OptFMORun:
			return "OPTFMO";
		case TypeOfRun::RamanRun:
			return "RAMAN";
		case TypeOfRun::NMRRun:
			return "NMR";
		case TypeOfRun::EDARun:
			return "EDARun";
		case TypeOfRun::MakeEFPRun:
			return "MAKEFP";
		case TypeOfRun::FreeStateFMORun:
			return "FMO0";
		case TypeOfRun::FMOHESSRun:
			return "FMOHESS";
		case TypeOfRun::GAMMARun:
			return "GAMMA";
		case TypeOfRun::ConicalRun:
			return "CONICAL";
		case TypeOfRun::CompRun:
			return "COMP";
		case TypeOfRun::NACMERun:
			return "NACME";
		case TypeOfRun::QMEFPEARun:
			return "QMEFPEA";
		default:
			return "unknown";
	}
}
const char * ControlGroup::GetGAMESSCCType(const CCRunType & r) {
	switch (r) {
		case CCRunType::CC_None:
			return "NONE";
		case CCRunType::CC_LCCD:
			return "LCCD";
		case CCRunType::CC_CCD:
			return "CCD";
		case CCRunType::CC_CCSD:
			return "CCSD";
		case CCRunType::CC_CCSDT:
			return "CCSD(T)";
		case CCRunType::CC_RCC:
			return "R-CC";
		case CCRunType::CC_CRCC:
			return "CR-CC";
		case CCRunType::CC_CRCCL:
			return "CR-CCL";
		case CCRunType::CC_CCSDTQ:
			return "CCSD(TQ)";
		case CCRunType::CC_CRCCQ:
			return "CR-CC(Q)";
		case CCRunType::CC_EOMCCSD:
			return "EOM-CCSD";
		case CCRunType::CC_CREOM:
			return "CR-EOM";
		case CCRunType::CC_CREOML:
			return "CR-EOML";
		case CCRunType::CC_IP_EOM2:
			return "IP-EOM2";
		case CCRunType::CC_IP_EOM3A:
			return "IP-EOM3A";
		case CCRunType::CC_EA_EOM2:
			return "EA-EOM2";
		case CCRunType::CC_EA_EOM3A:
			return "EA-EOM3A";
		default:
			return "unknown";
	}
}
CCRunType ControlGroup::SetCCType(CCRunType n) {
	if ((n >= CCRunType::CC_None) && (n < CCRunType::NumCCTypes)) CCType = n;
	return CCType;
}
CCRunType ControlGroup::SetCCType(std::string_view n) {
	const std::string text(n); //LocateKeyWord needs the terminator
	CCRunType NewType = CCRunType::CC_None;

	for (int i = 1; i < EnumValue(CCRunType::NumCCTypes); i++) {
		const char * test = GetGAMESSCCType((CCRunType)i);
		if (-1 < LocateKeyWord(text.c_str(), test, strlen(test), 8)) {
			NewType = (CCRunType)i;
			break;
		}
	}

	if (NewType <= CCRunType::CC_None) return CCRunType::CC_None;

	CCType = NewType;
	return CCType;
}
CCRunType ControlGroup::GetCCType(void) const {
	CCRunType result = CCType;

	if (GetSCFType() > GAMESS_SCFType::GAMESS_RHF) result = CCRunType::CC_None;
	if (GetCIType() > CIRunType::CI_None) result = CCRunType::CC_None;
	return result;
}
short ControlGroup::GetExeType(void) {
	if ((!ExeType)||(0<=LocateKeyWord(ExeType->c_str(), "RUN", 3,3))) return 0;	//Normal run
	if (0<=LocateKeyWord(ExeType->c_str(), "CHECK", 5,5)) return 1;
	if (0<=LocateKeyWord(ExeType->c_str(), "DEBUG", 5,5)) return 2;
	return 3;
}
short ControlGroup::SetExeType(const std::string & ExeText) {
	ExeType = ExeText;
	return static_cast<short>(ExeType->size());
}
short ControlGroup::SetExeType(short NewType) {
	if ((NewType < 0)||(NewType > 2)) return -1;
	ExeType.reset();
	if (NewType==1) {
		ExeType = "CHECK";
	} else if (NewType == 2) {
		ExeType = "DEBUG";
	}
	return NewType;
}
CIRunType ControlGroup::SetCIType(std::string_view CIText) {
	const std::string text(CIText); //FindKeyWord needs the terminator
	CIRunType newType = CIRunType::CI_None;
	if (-1 < FindKeyWord(text.c_str(), "GUGA", 4))
		newType = CIRunType::CI_GUGA;
	else if (-1 < FindKeyWord(text.c_str(), "ALDET", 5))
		newType = CIRunType::CI_ALDET;
	else if (-1 < FindKeyWord(text.c_str(), "ORMAS", 5))
		newType = CIRunType::CI_ORMAS;
	else if (-1 < FindKeyWord(text.c_str(), "CIS", 3))
		newType = CIRunType::CI_CIS;
	else if (-1 < FindKeyWord(text.c_str(), "FSOCI", 5))
		newType = CIRunType::CI_FSOCI;
	else if (-1 < FindKeyWord(text.c_str(), "GENCI", 5))
		newType = CIRunType::CI_GENCI;
	return SetCIType(newType);
}
const char * ControlGroup::GetCIType(const CIRunType & citype) const {
	switch (citype) {
		default:
			return "NONE";
		case CIRunType::CI_GUGA:
			return "GUGA";
		case CIRunType::CI_ALDET:
			return "ALDET";
		case CIRunType::CI_ORMAS:
			return "ORMAS";
		case CIRunType::CI_CIS:
			return "CIS";
		case CIRunType::CI_FSOCI:
			return "FSOCI";
		case CIRunType::CI_GENCI:
			return "GENCI";
	}
}
short ControlGroup::SetMaxIt(short NewVal) {
	if (NewVal>=0) MaxIt = NewVal;
	return MaxIt;
}
GAMESS_Localization ControlGroup::SetLocal(GAMESS_Localization NewVal) {
	if ((NewVal >= GAMESS_Localization::GAMESS_No_Localization) &&
		(NewVal < GAMESS_Localization::NumGAMESSLocalizations))
		Local = NewVal;
	return Local;
}
GAMESS_Localization ControlGroup::SetLocal(std::string_view t) {
	GAMESS_Localization temp = GAMESS_Localization::Invalid_Localization;
	for (int i = 0; i < EnumValue(GAMESS_Localization::NumGAMESSLocalizations); i++) {
		if (mmp::deck::IsKeyword(t, GAMESSLocalizationToText((GAMESS_Localization)i))) {
			temp = (GAMESS_Localization) i;
			break;
		}
	}
	if (temp != GAMESS_Localization::Invalid_Localization) Local = temp;
	return temp;
}
const char * ControlGroup::GAMESSLocalizationToText(GAMESS_Localization t) {
	switch (t) {
		case GAMESS_Localization::GAMESS_No_Localization:
			return "NONE";
		case GAMESS_Localization::GAMESS_BOYS_Localization:
			return "BOYS";
		case GAMESS_Localization::GAMESS_RUEDNBRG_Localization:
			return "RUEDNBRG";
		case GAMESS_Localization::GAMESS_POP_Localization:
			return "POP";
		case GAMESS_Localization::GAMESS_SVD_Localization:
			return "SVD";
		default:
			LogMessage("Attempt to convert invalid GAMESS Localization");
	}
	return "invalid";
}
const char * ControlGroup::GetFriendText(FriendType f) {
	switch (f) {
		case FriendType::Friend_HONDO:
			return "HONDO";
		case FriendType::Friend_MELDF:
			return "MELDF";
		case FriendType::Friend_GAMESSUK:
			return "GAMESSUK";
		case FriendType::Friend_GAUSSIAN:
			return "GAUSSIAN";
		case FriendType::Friend_ALL:
			return "ALL";
		default:
			LogMessage("Attempt to convert invalid Friend text");
	}
	return "invalid";	//Getting to here indicates a bad value
}
FriendType ControlGroup::TextToFriend(std::string_view c) {
	FriendType result = FriendType::Friend_None;
	for (int i = 0; i < EnumValue(FriendType::NumFriendTypes); i++) {
		if (mmp::deck::IsKeyword(c, GetFriendText((FriendType)i))) {
			result = (FriendType) i;
			break;
		}
	}
	return result;
}
FriendType ControlGroup::SetFriend(FriendType NewValue) {
	if ((NewValue >= FriendType::Friend_None) && (NewValue < FriendType::NumFriendTypes))
		Friend = NewValue;
	return (FriendType)Friend;
}
FriendType ControlGroup::SetFriend(std::string_view c) { return SetFriend(TextToFriend(c)); }
short ControlGroup::SetCharge(short NewCharge) {
	Charge = NewCharge;
	return Charge;
}
short ControlGroup::SetMultiplicity(short NewMult) {
	Multiplicity = NewMult;
	return Multiplicity;
}
bool ControlGroup::SetMolPlot(bool State) {
	if (Options & 1) Options -= 1;
	if (State) Options += 1;
	return ((Options & 1)?true:false);
}
bool ControlGroup::SetPlotOrb(bool State) {
	if (Options & (1<<1)) Options -= (1<<1);
	if (State) Options += (1<<1);
	return ((Options & (1<<1))?true:false);
}
bool ControlGroup::SetAIMPAC(bool State) {
	if (Options & (1<<2)) Options -= (1<<2);
	if (State) Options += (1<<2);
	return ((Options & (1<<2))?true:false);
}
bool ControlGroup::SetRPAC(bool State) {
	if (Options & (1<<3)) Options -= (1<<3);
	if (State) Options += (1<<3);
	return ((Options & (1<<3))?true:false);
}
bool ControlGroup::UseSphericalHarmonics(bool State) {
	if (Options & (1<<5)) Options -= (1<<5);
	if (State) Options += (1<<5);
	return ((Options & (1<<5))?true:false);
}
bool ControlGroup::SetNormF(bool State) {
	if (Options & (1<<6)) Options -= (1<<6);
	if (State) Options += (1<<6);
	return ((Options & (1<<6))?true:false);
}
bool ControlGroup::UseDFT(bool State) {
	if (Options & (1<<4)) Options -= (1<<4);
	if (State) Options += (1<<4);
	return (UseDFT());
}
bool ControlGroup::UseDFT(void) const {
	bool result = false;
	result = ((Options & (1<<4))?true:false);
	if (GetSCFType() > GAMESS_SCFType::GAMESS_ROHF) result = false;
	if (GetMPLevel() > 0) result = false;
	if (GetCIType() > CIRunType::CI_None) result = false;
	if (GetCCType() != CCRunType::CC_None) result = false;
	return result;
}
bool ControlGroup::SetNormP(bool State) {
	if (Options & (1<<7)) Options -= (1<<7);
	if (State) Options += (1<<7);
	return GetNormP();
}
void ControlGroup::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOControlGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IOCGSCFType:
					{
						const char * v = child->getValue();
						if (v) SetSCFType(v);
					}
						break;
					case MMP_IOCGRunType:
					{
						const char * v = child->getValue();
						if (v) SetRunType(v);
					}
						break;
					case MMP_IOCGExeType:
					{
						const char * v = child->getValue();
						if (v) SetExeType(v);
					}
						break;
					case MMP_IOCGMPLevel:
					{
						const char * v = child->getValue();
						if (v) {
							int mpl;
							if (1 == sscanf(v, "%d", &mpl)) SetMPLevel(mpl);
						}
					}
						break;
					case MMP_IOCGCIType:
					{
						const char * v = child->getValue();
						if (v) SetCIType(v);
					}
						break;
					case MMP_IOCGCCType:
					{
						const char * v = child->getValue();
						if (v) SetCCType(v);
					}
						break;
					case MMP_IOCGMaxIterations:
					{
						const char * v = child->getValue();
						if (v) {
							int mit;
							if (1 == sscanf(v, "%d", &mit)) SetMaxIt(mit);
						}
					}
						break;
					case MMP_IOCGCharge:
					{
						const char * v = child->getValue();
						if (v) {
							int chg;
							if (1 == sscanf(v, "%d", &chg)) SetCharge(chg);
						}
					}
						break;
					case MMP_IOCGMultiplicity:
					{
						const char * v = child->getValue();
						if (v) {
							int mul;
							if (1 == sscanf(v, "%d", &mul)) SetMultiplicity(mul);
						}
					}
						break;
					case MMP_IOCGLocalization:
					{
						const char * v = child->getValue();
						if (v) SetLocal(v);
					}
						break;
					case MMP_IOCGFriend:
					{
						const char * v = child->getValue();
						if (v) SetFriend(v);
					}
						break;
					case MMP_IOCGPrintOption:
					{
						const char * v = child->getValue();
						if (v) {
							int np;
							if (1 == sscanf(v, "%d", &np)) NPrint = np;
						}
					}
						break;
					case MMP_IOCGTolerance:
					{
						const char * v = child->getValue();
						if (v) {
							int it;
							if (1 == sscanf(v, "%d", &it)) ITol = it;
						}
					}
						break;
					case MMP_IOCGCutoff:
					{
						const char * v = child->getValue();
						if (v) {
							int it;
							if (1 == sscanf(v, "%d", &it)) ICut = it;
						}
					}
						break;
					case MMP_IOCGMolPlt:
						if (child->getBoolValue(tb))
							SetMolPlot(tb);
						break;
					case MMP_IOCGPlotOrb:
						if (child->getBoolValue(tb))
							SetPlotOrb(tb);
						break;
					case MMP_IOCGAIMPac:
						if (child->getBoolValue(tb))
							SetAIMPAC(tb);
						break;
					case MMP_IOCGRPac:
						if (child->getBoolValue(tb))
							SetRPAC(tb);
						break;
					case MMP_IOCGDFTActive:
						if (child->getBoolValue(tb))
							UseDFT(tb);
						break;
					case MMP_IOCGSphericalHarm:
						if (child->getBoolValue(tb))
							UseSphericalHarmonics(tb);
						break;
					case MMP_IOCGNormF:
						if (child->getBoolValue(tb))
							SetNormF(tb);
						break;
					case MMP_IOCGNormP:
						if (child->getBoolValue(tb))
							SetNormP(tb);
						break;
					default:
					{
						LogMessage("Unknown control group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
void ControlGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOControlGroupElement));
	if (SCFType != GAMESS_SCFType::GAMESSDefaultSCFType)
		Ele->addChildElement(CML_convert(MMP_IOCGSCFType), GetSCFTypeText());
	if (ExeType) Ele->addChildElement(CML_convert(MMP_IOCGExeType), ExeType->c_str());
	Ele->addChildElement(CML_convert(MMP_IOCGCIType), GetCIType(GetCIType()));
	Ele->addChildElement(CML_convert(MMP_IOCGRunType), GetGAMESSRunText(GetRunType()));
	snprintf(line, kMaxLineLength, "%d", GetMPLevel());
	Ele->addChildElement(CML_convert(MMP_IOCGMPLevel), line);
	if (GetCCType() != CCRunType::CC_None)
		Ele->addChildElement(CML_convert(MMP_IOCGCCType), GetGAMESSCCType(GetCCType()));
	if (MaxIt) {
		snprintf(line, kMaxLineLength, "%d", MaxIt);
		Ele->addChildElement(CML_convert(MMP_IOCGMaxIterations), line);
	}
	if (Charge) {
		snprintf(line, kMaxLineLength, "%d", Charge);
		Ele->addChildElement(CML_convert(MMP_IOCGCharge), line);
	}
	if (Multiplicity) {
		snprintf(line, kMaxLineLength, "%d", Multiplicity);
		Ele->addChildElement(CML_convert(MMP_IOCGMultiplicity), line);
	}
	if (Local != GAMESS_Localization::GAMESS_No_Localization) {
		Ele->addChildElement(CML_convert(MMP_IOCGLocalization), GetLocalText());
	}
	if (Friend !=
		FriendType::
			Friend_None) { //punchs out input to other programs, disables exetype (forces check run)
		Ele->addChildElement(CML_convert(MMP_IOCGFriend), GetFriendText());
	}
	if (NPrint) {
		snprintf(line, kMaxLineLength, "%d", NPrint);
		Ele->addChildElement(CML_convert(MMP_IOCGPrintOption), line);
	}
	if (ITol) {
		snprintf(line, kMaxLineLength, "%d", ITol);
		Ele->addChildElement(CML_convert(MMP_IOCGTolerance), line);
	}
	if (ICut) {
		snprintf(line, kMaxLineLength, "%d", ICut);
		Ele->addChildElement(CML_convert(MMP_IOCGCutoff), line);
	}
	if (GetMolPlot()) Ele->addChildElement(CML_convert(MMP_IOCGMolPlt), trueXML);
	if (GetPlotOrb()) Ele->addChildElement(CML_convert(MMP_IOCGPlotOrb), trueXML);
	if (GetAIMPAC()) Ele->addChildElement(CML_convert(MMP_IOCGAIMPac), trueXML);
	if (GetRPAC()) Ele->addChildElement(CML_convert(MMP_IOCGRPac), trueXML);
	if (UseDFT()) Ele->addChildElement(CML_convert(MMP_IOCGDFTActive), trueXML);
	if (UseSphericalHarmonics()) Ele->addChildElement(CML_convert(MMP_IOCGSphericalHarm), trueXML);
	if (GetNormF()) Ele->addChildElement(CML_convert(MMP_IOCGNormF), trueXML);
	if (GetNormP()) Ele->addChildElement(CML_convert(MMP_IOCGNormP), trueXML);
}
void ControlGroup::WriteToFile(BufferFile *File, InputData *IData, long NumElectrons) {
	using namespace mmp::deck;
	struct Context {
		ControlGroup & control;  ///< not const: GetExeType is not
		const InputData & input; ///< $CONTRL also carries settings of other groups
		bool oddElectrons;
	};
	static const Keyword<Context> keywords[] = {
		{"SCFTYP",
		 [](const Context & c) {
			 if (c.control.SCFType != GAMESS_SCFType::GAMESSDefaultSCFType)
				 return Text(c.control.GetSCFTypeText());
			 return Text(c.oddElectrons ? "ROHF" : "RHF"); //the default wavefunction
		 }},
		{"RUNTYP",
		 [](const Context & c) {
			 const TypeOfRun t = c.control.GetRunType();
			 return Text(GetGAMESSRunText(t <= TypeOfRun::InvalidRunType ? TypeOfRun::Energy : t));
		 }},
		{"EXETYP",
		 [](const Context & c) { //FRIEND replaces EXETYP
			 return c.control.ExeType && c.control.Friend == FriendType::Friend_None
						? c.control.ExeType
						: std::nullopt;
		 }},
		{"MPLEVL", [](const Context & c) { return Flag(c.control.GetMPLevel() > 0, "2"); }},
		{"CITYP",
		 [](const Context & c) {
			 //also with SCFTYP=NONE (and no CI type: CITYP=NONE)
			 const bool ci = c.control.GetCIType() != CIRunType::CI_None ||
							 c.control.GetSCFType() == GAMESS_SCFType::GAMESS_NO_SCF;
			 return ci ? Text(c.control.GetCIType(c.control.GetCIType())) : std::nullopt;
		 }},
		{"CCTYP",
		 [](const Context & c) {
			 return c.control.GetCCType() != CCRunType::CC_None
						? Text(GetGAMESSCCType(c.control.CCType))
						: std::nullopt;
		 }},
		{"DFTTYP",
		 [](const Context & c) {
			 return c.control.UseDFT() ? Text(c.input.DFT.GetFunctionalText()) : std::nullopt;
		 }},
		{"MAXIT", [](const Context & c) { return NonZero(c.control.MaxIt); }},
		{"ICHARG", [](const Context & c) { return NonZero(c.control.Charge); }},
		{"MULT",
		 [](const Context & c) {
			 if (c.control.Multiplicity) return Int(c.control.Multiplicity);
			 return Flag(c.oddElectrons, "2"); //odd electron systems get a default doublet
		 }},
		{"LOCAL",
		 [](const Context & c) {
			 return c.control.Local != GAMESS_Localization::GAMESS_No_Localization
						? Text(c.control.GetLocalText())
						: std::nullopt;
		 }},
		{"PP",
		 [](const Context & c) {
			 const BasisGroup * basis = c.input.Basis.get();
			 return basis && basis->GetECPPotential() ? Text(basis->GetECPPotentialText())
													  : std::nullopt;
		 }},
		{"ISPHER",
		 [](const Context & c) { //the correlation consistent and PC sets need it
			 const BasisGroup * basis = c.input.Basis.get();
			 const GAMESS_BasisSet set = basis ? static_cast<GAMESS_BasisSet>(basis->GetBasis())
											   : GAMESS_BasisSet::GAMESS_BS_None;
			 const bool sphericalSet = set >= GAMESS_BasisSet::GAMESS_BS_CC_PVDZ &&
									   set <= GAMESS_BasisSet::GAMESS_BS_APC4;
			 return Flag(c.control.UseSphericalHarmonics() || sphericalSet, "1");
		 }},
		{"COORD",
		 [](const Context & c) {
			 const DataGroup * data = c.input.Data.get();
			 return data && data->GetCoordType() != CoordinateType::invalidCoordinateType
						? Text(data->GetCoordText())
						: std::nullopt;
		 }},
		{"UNITS",
		 [](const Context & c) { return Flag(c.input.Data && c.input.Data->GetUnits(), "BOHR"); }},
		{"NZVAR",
		 [](const Context & c) {
			 return c.input.Data ? NonZero(c.input.Data->GetNumZVar()) : std::nullopt;
		 }},
		{"NOSYM",
		 [](const Context & c) { return Flag(c.input.Data && !c.input.Data->GetUseSym(), "1"); }},
		//punchs out input to other programs, disables exetype (forces check run)
		{"FRIEND",
		 [](const Context & c) {
			 return c.control.Friend != FriendType::Friend_None ? Text(c.control.GetFriendText())
																: std::nullopt;
		 }},
		{"MOLPLT", [](const Context & c) { return Flag(c.control.GetMolPlot()); }},
		{"PLTORB", [](const Context & c) { return Flag(c.control.GetPlotOrb()); }},
		//not for check runs (which includes FRIEND)
		{"AIMPAC",
		 [](const Context & c) {
			 return Flag(c.control.GetExeType() != 1 &&
						 c.control.Friend == FriendType::Friend_None && c.control.GetAIMPAC());
		 }},
		{"RPAC",
		 [](const Context & c) {
			 return Flag(c.control.GetExeType() != 1 &&
						 c.control.Friend == FriendType::Friend_None && c.control.GetRPAC());
		 }},
	};
	File->WriteLine(" $CONTRL ", false);
	WriteKeywords(File, keywords, Context{*this, *IData, (NumElectrons & 1) != 0});
	File->WriteLine("$END", true);
}
void ControlGroup::RevertControlPane(ControlGroup *OldData) {
	RunType = OldData->RunType;
	SCFType = OldData->SCFType;
	SetMPLevel(OldData->GetMPLevel());
	UseDFT(OldData->UseDFT());
	SetCIType(OldData->GetCIType());
	SetCCType(OldData->GetCCType());
	MaxIt = OldData->MaxIt;
	ExeType = OldData->ExeType;
	Local = OldData->Local;
	Charge = OldData->Charge;
	Multiplicity = OldData->Multiplicity;
}
void ControlGroup::RevertProgPane(ControlGroup *OldData) {
	SetMolPlot(OldData->GetMolPlot());
	SetPlotOrb(OldData->GetPlotOrb());
	SetAIMPAC(OldData->GetAIMPAC());
	SetRPAC(OldData->GetRPAC());
	SetFriend(OldData->GetFriend());
}
