/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	InputGroupsSolver.cpp

	SCFGroup, MP2Group, HessianGroup, StatPtGroup: wavefunction and geometry search groups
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


SCFGroup::SCFGroup(void) {
	InitData();
}
void SCFGroup::InitData(void) {
	SOGTolerance = EnErrThresh = DEMCutoff = DampCutoff = 0.0;
	ConvCriteria = MaxDIISEq = MVOCharge = 0;
	Punch = Options1 = ConverganceFlags = 0;
	GVBNumCoreOrbs = GVBNumOpenShells = GVBNumPairs = 0;
		//default Direct SCF to true. This is not the GAMESS default
		//but is better in most cases.
	SetDirectSCF(true);
	SetFockDiff(true);
}
bool SCFGroup::SetDirectSCF(bool State) {
	if (Options1 & 1) Options1--;
	if (State) Options1 ++;
	return GetDirectSCF();
}
bool SCFGroup::SetFockDiff(bool State) {
	if (Options1 & 2) Options1 -= 2;
	if (State) Options1 += 2;
	return GetFockDiff();
}
bool SCFGroup::SetUHFNO(bool State) {
	if (Options1 & 4) Options1 -= 4;
	if (State) Options1 += 4;
	return GetUHFNO();
}
short SCFGroup::SetConvergance(short NewConv) {
	if (NewConv > 0) ConvCriteria = NewConv;
	return ConvCriteria;
}
void SCFGroup::WriteToFile(BufferFile *File, InputData *IData) {
	using namespace mmp::deck;
	struct Context {
		const SCFGroup & scf;
		bool gvb; ///< GVB runs have their own orbital settings
	};
	static const Keyword<Context> keywords[] = {
		{"DIRSCF", [](const Context & c) { return Flag(c.scf.GetDirectSCF()); }},
		//Fock differencing requires direct SCF
		{"FDIFF",
		 [](const Context & c) {
			 return Flag(c.scf.GetDirectSCF() && !c.scf.GetFockDiff(), ".FALSE.");
		 }},
		{"NCONV",
		 [](const Context & c) {
			 return c.scf.ConvCriteria > 0 ? Int(c.scf.ConvCriteria) : std::nullopt;
		 }},
		{"DIIS", [](const Context & c) { return Flag(c.scf.GetDIIS(), ".T."); }},
		{"SOSCF", [](const Context & c) { return Flag(c.scf.GetSOSCF(), ".T."); }},
		{"EXTRAP", [](const Context & c) { return Flag(c.scf.GetExtrapolation(), ".T."); }},
		{"DAMP", [](const Context & c) { return Flag(c.scf.GetDamp(), ".T."); }},
		{"SHIFT", [](const Context & c) { return Flag(c.scf.GetShift(), ".T."); }},
		{"RSTRCT", [](const Context & c) { return Flag(c.scf.GetRestriction(), ".T."); }},
		{"DEM", [](const Context & c) { return Flag(c.scf.GetDEM(), ".T."); }},
		//reduced orbital printout, GAMESS takes up to four values
		{"NPREO(1)",
		 [](const Context & c) -> Value {
			 const std::vector<long> & n = c.scf.NPREOVector;
			 if (n.empty()) return std::nullopt;
			 std::string list = mmp::Format("%ld", n[0]);
			 for (std::size_t i = 1; i < n.size() && i < 4; i++) list += mmp::Format(",%ld", n[i]);
			 return list;
		 }},
		//UHF Natural Orbitals
		{"UHFNOS", [](const Context & c) { return Flag(c.scf.GetUHFNO()); }},
		{"NCO", [](const Context & c) { return c.gvb ? Int(c.scf.GVBNumCoreOrbs) : std::nullopt; }},
		{"NPAIR",
		 [](const Context & c) {
			 return c.gvb && c.scf.GVBNumPairs > 0 ? Int(c.scf.GVBNumPairs) : std::nullopt;
		 }},
		{"NSETO",
		 [](const Context & c) {
			 return c.gvb && c.scf.GVBNumOpenShells > 0 ? Int(c.scf.GVBNumOpenShells)
														: std::nullopt;
		 }},
	};
	const GAMESS_SCFType scfType = IData->Control->GetSCFType();
	//first determine wether or not the SCF group needs to be punched
	if (scfType > GAMESS_SCFType::GAMESS_GVB) return; //not relavent to the selected SCF type
	const bool gvb = scfType == GAMESS_SCFType::GAMESS_GVB;
	if (!(ConvCriteria > 0 || GetDirectSCF() || gvb || NPREOVector.size() > 0)) return;

	File->WriteLine(" $SCF ", false);
	WriteKeywords(File, keywords, Context{*this, gvb});
	//the open shell degeneracies, an array written in its own pieces
	if (gvb && GVBNumOpenShells > 0) {
		File->WriteLine("NO=", false);
		std::ostringstream temp;
		for (long i = 0; i < GVBNumOpenShells; i++) {
			if (i != 0) temp << ",";
			if (i < static_cast<long>(GVBOpenShellDeg.size())) {
				temp << GVBOpenShellDeg[i];
			} else {
				temp << "0"; //default value
			}
		}
		temp << " ";
		File->WriteLine(temp.str().c_str(), false);
	}
	File->WriteLine("$END", true);
}
void SCFGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOSCFGroupElement));
	if (GetConvergance()) {
		snprintf(line, kMaxLineLength, "%d", GetConvergance());
		Ele->addChildElement(CML_convert(MMP_IOSGConvCriteria), line);
	}
	Ele->addBoolChildElement(CML_convert(MMP_IOSGDirectSCF), GetDirectSCF());
	Ele->addBoolChildElement(CML_convert(MMP_IOSGFockDiff), GetFockDiff());
	if (GetUHFNO()) Ele->addChildElement(CML_convert(MMP_IOSGUHFNauralOrbitals), trueXML);
	if (GetExtrapolation()) Ele->addChildElement(CML_convert(MMP_IOSGExtrap), trueXML);
	if (GetDamp()) Ele->addChildElement(CML_convert(MMP_IOSGDamp), trueXML);
	if (GetShift()) Ele->addChildElement(CML_convert(MMP_IOSGShift), trueXML);
	if (GetRestriction()) Ele->addChildElement(CML_convert(MMP_IOSGRestriction), trueXML);
	if (GetDIIS()) Ele->addChildElement(CML_convert(MMP_IOSGDIIS), trueXML);
	if (GetSOSCF()) Ele->addChildElement(CML_convert(MMP_IOSGSOSCF), trueXML);
	if (GetDEM()) Ele->addChildElement(CML_convert(MMP_IOSGDEM), trueXML);
	if (GetGVBNumCoreOrbs()>0) {
		snprintf(line, kMaxLineLength, "%ld", GetGVBNumCoreOrbs());
		Ele->addChildElement(CML_convert(MMP_IOSGGVBNumCoreOrbs), line);
	}
	if (GetGVBNumPairs()>0) {
		snprintf(line, kMaxLineLength, "%ld", GetGVBNumPairs());
		Ele->addChildElement(CML_convert(MMP_IOSGGVBNumPairs), line);
	}
	if (GetGVBNumOpenShells()>0) {
		snprintf(line, kMaxLineLength, "%ld", GetGVBNumOpenShells());
		Ele->addChildElement(CML_convert(MMP_IOSGGVBNumOpenShells), line);
		Ele->AddLongArray(GVBOpenShellDeg, CML_convert(MMP_IOSCFArrayElement), CML_convert(MMP_IOSGGVBOpenShellDeg));
	}
	if (NPREOVector.size()>0) {
		Ele->AddLongArray(NPREOVector, CML_convert(MMP_IOSCFArrayElement), CML_convert(MMP_IOSCFNPREOArrayElement));
	}

}
void SCFGroup::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOSCFGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				long temp;
				switch (item) {
					case MMP_IOSGConvCriteria:
					{
						if (child->getLongValue(temp)) {
							SetConvergance(temp);
						}
					}
						break;
					case MMP_IOSGDirectSCF:
						if (child->getBoolValue(tb))
							SetDirectSCF(tb);
						break;
					case MMP_IOSGFockDiff:
						if (child->getBoolValue(tb))
							SetFockDiff(tb);
						break;
					case MMP_IOSGUHFNauralOrbitals:
						if (child->getBoolValue(tb))
							SetUHFNO(tb);
						break;
					case MMP_IOSGExtrap:
						if (child->getBoolValue(tb))
							SetExtrapolation(tb);
						break;
					case MMP_IOSGDamp:
						if (child->getBoolValue(tb))
							SetDamp(tb);
						break;
					case MMP_IOSGShift:
						if (child->getBoolValue(tb))
							SetShift(tb);
						break;
					case MMP_IOSGRestriction:
						if (child->getBoolValue(tb))
							SetRestriction(tb);
						break;
					case MMP_IOSGDIIS:
						if (child->getBoolValue(tb))
							SetDIIS(tb);
						break;
					case MMP_IOSGSOSCF:
						if (child->getBoolValue(tb))
							SetSOSCF(tb);
						break;
					case MMP_IOSGDEM:
						if (child->getBoolValue(tb))
							SetDEM(tb);
						break;
					case MMP_IOSGGVBNumCoreOrbs:
						if (child->getLongValue(temp))
							SetGVBNumCoreOrbs(temp);
						break;
					case MMP_IOSGGVBNumPairs:
						if (child->getLongValue(temp))
							SetGVBNumPairs(temp);
						break;
					case MMP_IOSGGVBNumOpenShells:
						if (child->getLongValue(temp))
							SetGVBNumOpenShells(temp);
						break;
					case MMP_IOSCFArrayElement:
						//Check the title attribute, but there should be only one array
						CML_convert(child->getAttributeValue(CML_convert(titleAttr)),item);
						if (item == MMP_IOSGGVBOpenShellDeg) {
							GVBOpenShellDeg.clear();
							//This implies that this item must follow the NumOpenShells item.
							child->getLongArray(GVBNumOpenShells, GVBOpenShellDeg);
						} else if (item == MMP_IOSCFNPREOArrayElement) {
							NPREOVector.clear();
							child->getLongArray(4, NPREOVector);
						}
						break;
					default:
					{
						LogMessage("Skipping unknown XML Element: %s", child->getName());
					}
				}
			}
		}
	}
}
void SCFGroup::SetGVBNumOpenShells(const long &no) {
	if (no >= 0) {
		GVBNumOpenShells = no;
		for (int i=(int) GVBOpenShellDeg.size(); i<GVBNumOpenShells; i++) {
			GVBOpenShellDeg.push_back(0);	//The GAMESS default is 0, maybe 1 is a better default?
		}
	}
}
void SCFGroup::SetGVBNODegValue(int index, long value) {
	if ((index >= 0)&&(value >= 0)&&(index < static_cast<int>(GVBOpenShellDeg.size()))) {
		GVBOpenShellDeg[index] = value;
	}
}
MP2Group::MP2Group(void) {
	InitData();
}
void MP2Group::InitData(void) {
	CutOff = 0.0;
	NumCoreElectrons = -1;
	Memory = 0;
	Method = AOInts = LMOMP2 = 0;
	MP2Prop = false;
}
double MP2Group::SetIntCutoff(double NewCutoff) {
	if (NewCutoff > 0.0) CutOff = NewCutoff;
	return CutOff;
}
long MP2Group::SetNumCoreElectrons(long NewNum) {
	if (NewNum>=0) NumCoreElectrons = NewNum;
	return NumCoreElectrons;
}
long MP2Group::SetMemory(long NewMem) {
	if (NewMem >= 0) Memory = NewMem;
	return Memory;
}
char MP2Group::SetMethod(char NewMethod) {
	if ((NewMethod==2)||(NewMethod==3)) Method = NewMethod;
	return Method;
}
const char * MP2Group::GetAOIntMethodText(void) const {
	if (AOInts == 0) return NULL;
	if (AOInts == 1) return "DUP";
	return "DIST";
}
void MP2Group::SetAOIntMethod(std::string_view t) {
	if (mmp::deck::IsKeyword(t, "DUP"))
		AOInts = 1;
	else if (mmp::deck::IsKeyword(t, "DIST"))
		AOInts = 2;
}
char MP2Group::SetAOIntMethod(char NewMethod) {
	if ((NewMethod == 1)||(NewMethod == 2)) AOInts = NewMethod;
	return AOInts;
}
bool MP2Group::GetLMOMP2(void) const {
	if (LMOMP2) return true;
	return false;
}
bool MP2Group::SetLMOMP2(bool State) {
	if (State) LMOMP2 = true;
	else LMOMP2 = false;
	return LMOMP2;
}
void MP2Group::WriteToFile(BufferFile *File, InputData *IData) {
	using namespace mmp::deck;
	struct Context {
		const MP2Group & mp2;
		const ControlGroup & control;
	};
	static const Keyword<Context> keywords[] = {
		//core electrons
		{"NACORE",
		 [](const Context & c) {
			 return c.mp2.NumCoreElectrons >= 0 ? Int(c.mp2.NumCoreElectrons) : std::nullopt;
		 }},
		{"NBCORE",
		 [](const Context & c) {
			 const bool beta = c.mp2.NumCoreElectrons >= 0 &&
							   c.control.GetSCFType() == GAMESS_SCFType::GAMESS_UHF;
			 return beta ? Int(c.mp2.NumCoreElectrons) : std::nullopt;
		 }},
		{"MP2PRP",
		 [](const Context & c) {
			 return Flag(c.control.GetRunType() <= TypeOfRun::Energy && c.mp2.GetMP2Prop());
		 }},
		{"LMOMP2", [](const Context & c) { return Flag(c.mp2.GetLMOMP2()); }},
		{"NWORD", [](const Context & c) { return NonZero(c.mp2.Memory); }},
		{"CUTOFF",
		 [](const Context & c) {
			 return c.mp2.CutOff > 0.0 ? Value(mmp::Format("%.2e", c.mp2.CutOff)) : std::nullopt;
		 }},
		{"METHOD", [](const Context & c) { return NonZero(c.mp2.Method); }},
		//AO storage
		{"AOINTS",
		 [](const Context & c) {
			 return c.mp2.AOInts ? Text(c.mp2.GetAOIntMethodText()) : std::nullopt;
		 }},
	};
	//first determine wether or not the MP2 group needs to be punched
	if (IData->Control->GetMPLevel() != 2) return;	//Don't punch if MP2 isn't active
	const bool anySet =
		(NumCoreElectrons >= 0) || Memory || Method || AOInts || GetLMOMP2() || (CutOff > 0.0);
	if (!anySet) return;

	File->WriteLine(" $MP2 ", false);
	WriteKeywords(File, keywords, Context{*this, *IData->Control});
	File->WriteLine("$END", true);
}
void MP2Group::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOMP2GroupElement));
	if (NumCoreElectrons) {
		snprintf(line, kMaxLineLength, "%ld", NumCoreElectrons);
		Ele->addChildElement(CML_convert(MMP_IOMGNumCoreElectrons), line);
	}
	if (CutOff > 0.0) {
		snprintf(line, kMaxLineLength, "%lf", CutOff);
		Ele->addChildElement(CML_convert(MMP_IOMGCutOff), line);
	}
	if (Memory) {
		snprintf(line, kMaxLineLength, "%ld", Memory);
		Ele->addChildElement(CML_convert(MMP_IOMGMemory), line);
	}
	if (Method) {
		snprintf(line, kMaxLineLength, "%d", Method);
		Ele->addChildElement(CML_convert(MMP_IOMGTransMethod), line);
	}
	if (AOInts) Ele->addChildElement(CML_convert(MMP_IOMGAOInts), GetAOIntMethodText());
	if (GetLMOMP2()) Ele->addChildElement(CML_convert(MMP_IOMGLMOMP2), trueXML);
	if (GetMP2Prop()) Ele->addChildElement(CML_convert(MMP_IOMP2MP2PRP), trueXML);
}
void MP2Group::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOMP2GroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				switch (item) {
					case MMP_IOMGNumCoreElectrons:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetNumCoreElectrons(temp);
						}
					}
						break;
					case MMP_IOMGCutOff:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetIntCutoff(temp);
						}
					}
						break;
					case MMP_IOMGMemory:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetMemory(temp);
						}
					}
						break;
					case MMP_IOMGTransMethod:
					{
						long temp;
						if (child->getLongValue(temp)) {
							Method = temp;
						}
					}
						break;
					case MMP_IOMGAOInts:
					{
						const char * v = child->getValue();
						if (v) {
							SetAOIntMethod(v);
						}
					}
						break;
					case MMP_IOMGLMOMP2:
					{
						bool tb;
						if (child->getBoolValue(tb))
							SetLMOMP2(tb);
					}
						break;
					case MMP_IOMP2MP2PRP:
					{
						bool tb;
						if (child->getBoolValue(tb))
							SetMP2Prop(tb);
					}
						break;
					default:
					{
						LogMessage("Unknown MP2 group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
void HessianGroup::InitData(void) {
	DisplacementSize = 0.01f;
	FrequencyScaleFactor = 1.0f;
	BitOptions = 17;	//bit 1 + bit 5
}
void HessianGroup::WriteToFile(BufferFile *File, InputData *IData) {
	using namespace mmp::deck;
	struct Context {
		const HessianGroup & hess;
		bool analytic; ///< asked for and possible; otherwise seminumeric
	};
	static const Keyword<Context> keywords[] = {
		{"METHOD", [](const Context & c) { return Text(c.analytic ? "ANALYTIC" : "SEMINUM"); }},
		{"NVIB",
		 [](const Context & c) { return Flag(!c.analytic && c.hess.GetDoubleDiff(), "2"); }},
		{"VIBSIZ",
		 [](const Context & c) {
			 //written only when not the default; 0.01f, as the double 0.01 differs from it
			 const bool set = !c.analytic && c.hess.DisplacementSize != 0.01f;
			 return set ? Value(mmp::Format("%f", c.hess.DisplacementSize)) : std::nullopt;
		 }},
		{"PURIFY", [](const Context & c) { return Flag(c.hess.GetPurify()); }},
		{"PRTIFC", [](const Context & c) { return Flag(c.hess.GetPrintFC()); }},
		//vib analysis is written either way
		{"VIBANL",
		 [](const Context & c) { return Text(c.hess.GetVibAnalysis() ? ".TRUE." : ".FALSE."); }},
		{"SCLFAC",
		 [](const Context & c) {
			 const bool set = c.hess.GetVibAnalysis() && c.hess.FrequencyScaleFactor != 1.0;
			 return set ? Value(mmp::Format("%f", c.hess.FrequencyScaleFactor)) : std::nullopt;
		 }},
	};
	//Only output a force group if it's relevant to the overall run options
	if (! IsHessianGroupNeeded(IData)) return;

	const bool analytic = GetAnalyticMethod() && IsAnalyticHessianPossible(IData);
	File->WriteLine(" $FORCE ", false);
	WriteKeywords(File, keywords, Context{*this, analytic});
	File->WriteLine("$END", true);
}
void HessianGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOHessianGroupElement));
	if (DisplacementSize > 0.0) {
		snprintf(line, kMaxLineLength, "%f", DisplacementSize);
		Ele->addChildElement(CML_convert(MMP_IOHGDisplacementSize), line);
	}
	if (FrequencyScaleFactor > 0.0) {
		snprintf(line, kMaxLineLength, "%lf", FrequencyScaleFactor);
		Ele->addChildElement(CML_convert(MMP_IOHGFrequencyScaleFactor), line);
	}
	if (GetAnalyticMethod()) Ele->addChildElement(CML_convert(MMP_IOHGMethod), "analytic");
	else Ele->addChildElement(CML_convert(MMP_IOHGMethod), "numeric");
	if (GetPurify()) Ele->addChildElement(CML_convert(MMP_IOHGPurify), trueXML);
	if (GetPrintFC()) Ele->addChildElement(CML_convert(MMP_IOHGInternalFC), trueXML);
	if (GetVibAnalysis()) Ele->addChildElement(CML_convert(MMP_IOHGVibAnalysis), trueXML);
}
void HessianGroup::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOHessGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IOHGDisplacementSize:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetDisplacementSize(temp);
						}
					}
						break;
					case MMP_IOHGFrequencyScaleFactor:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetFreqScale(temp);
						}
					}
						break;
					case MMP_IOHGMethod:
					{
						const char * v = child->getValue();
						if (v) {
							if (!strcasecmp(v, "analytic")) SetAnalyticMethod(true);
							else if (!strcasecmp(v, "numeric")) SetAnalyticMethod(false);
						}
					}
						break;
					case MMP_IOHGPurify:
						if (child->getBoolValue(tb))
							SetPurify(tb);
						break;
					case MMP_IOHGInternalFC:
						if (child->getBoolValue(tb))
							SetPrintFC(tb);
						break;
					case MMP_IOHGVibAnalysis:
						if (child->getBoolValue(tb))
							SetVibAnalysis(tb);
						break;
					default:
					{
						LogMessage("Unknown hessian group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
bool HessianGroup::IsAnalyticHessianPossible(const InputData * IData) {
	//Check based on the SCF type
	//This is only part of the current rules. It probably covers the common cases though.
	//ToDo: Match this test up more closely with the state of GAMESS.
	bool result = (((IData->Control->GetSCFType() == GAMESS_SCFType::GAMESS_RHF) ||
					(IData->Control->GetSCFType() == GAMESS_SCFType::GAMESS_ROHF) ||
					(IData->Control->GetSCFType() == GAMESS_SCFType::GAMESS_GVB) ||
					(IData->Control->GetSCFType() == GAMESS_SCFType::GAMESSDefaultSCFType)) &&
				   (IData->Control->GetMPLevel() <= 0) && (!IData->Control->UseDFT()));
	//Analytic hessians are not available for semi-emperical basis sets
	const GAMESS_BasisSet basis = static_cast<GAMESS_BasisSet>(IData->Basis->GetBasis());
	if (basis == GAMESS_BasisSet::GAMESS_BS_MNDO || basis == GAMESS_BasisSet::GAMESS_BS_AM1 ||
		basis == GAMESS_BasisSet::GAMESS_BS_PM3)
		return false;

	return result;
}
bool HessianGroup::IsHessianGroupNeeded(const InputData * IData) {
	bool result = false;
	//Hessians are computed with runtyp of hessian, optimize or sadpoint
	//optimize/sadpoint runs using Hess=Calc or hssend=.t.
	if ((IData->Control->GetRunType() == TypeOfRun::HessianRun) ||
		(IData->Control->GetRunType() == TypeOfRun::G3MP2))
		result = true;
	else if ((IData->Control->GetRunType() == TypeOfRun::OptimizeRun) ||
			 (IData->Control->GetRunType() == TypeOfRun::SadPointRun)) {
		if (IData->StatPt) {
			if (IData->StatPt->GetHessMethod() == 3) result = true;
			if (IData->StatPt->GetHessEndFlag()) result = true;
		}
	}
	return result;
}
void StatPtGroup::InitData(void) {
	OptConvergance = 0.0001f;
	InitTrustRadius = 0.0f;
	MaxTrustRadius = 0.0f;
	MinTrustRadius = 0.05f;
	StatJumpSize = 0.01f;
	ModeFollow = 1;
	BitOptions = 0;
	method = 3;
	MaxSteps = 20;
	nRecalcHess = 0;
	SetRadiusUpdate(true);
}
const char * StatPtGroup::GetMethodText(OptMethod type) {
	switch (type) {
		case OptMethod::StatPt_OptMethod_NR:
			return "NR";
		case OptMethod::StatPt_OptMethod_RFO:
			return "RFO";
		case OptMethod::StatPt_OptMethod_QA:
			return "QA";
		case OptMethod::StatPt_OptMethod_Schlegel:
			return "SCHLEGEL";
		case OptMethod::StatPt_OptMethod_ConOpt:
			return "CONOPT";
		default:
			LogMessage("Invalid method in GetMethodText");
	}
	return "invalid";
}
bool StatPtGroup::SetMethod(std::string_view text) {
	for (int i = EnumValue(OptMethod::StatPt_OptMethod_NR);
		 i < EnumValue(OptMethod::NumberStatPtOptMethods); i++) {
		if (mmp::deck::IsKeyword(text, GetMethodText((OptMethod)i))) {
			SetMethod(i);
			return true;
		}
	}
	return false;
}
const char * StatPtGroup::GetHessUpdateMethodText(HessUpdateMethod type) {
	switch (type) {
		case HessUpdateMethod::StatPt_HessUpdateMethod_Guess:
			return "GUESS";
		case HessUpdateMethod::StatPt_HessUpdateMethod_Read:
			return "READ";
		case HessUpdateMethod::StatPt_HessUpdateMethod_Calc:
			return "CALC";
		default:
			LogMessage("Invalid hess update in GetHessUpdateMethodText");
	}
	return "invalid";
}
bool StatPtGroup::SetHessMethod(std::string_view text) {
	for (int i = EnumValue(HessUpdateMethod::StatPt_HessUpdateMethod_Guess);
		 i < EnumValue(HessUpdateMethod::NumberStatPtHessUpdateMethods); i++) {
		if (mmp::deck::IsKeyword(text, GetHessUpdateMethodText((HessUpdateMethod)i))) {
			SetHessMethod(i);
			return true;
		}
	}
	return false;
}
void StatPtGroup::WriteToFile(BufferFile *File, InputData *IData) {
	using namespace mmp::deck;
	struct Context {
		const StatPtGroup & opt;
		TypeOfRun runType;
		bool trustRadius; ///< RFO and QA step within a trust radius
	};
	static const Keyword<Context> keywords[] = {
		//the convergance criteria and number of steps are written by default, just
		//to remind the user of their values. Everything else is optional.
		{"OPTTOL", [](const Context & c) { return Real(c.opt.GetOptConvergance()); }},
		{"NSTEP", [](const Context & c) { return Int(c.opt.GetMaxSteps()); }},
		{"Method",
		 [](const Context & c) {
			 const OptMethod method = static_cast<OptMethod>(c.opt.GetMethod());
			 return method != OptMethod::StatPt_OptMethod_QA ? Text(GetMethodText(method))
															 : std::nullopt;
		 }},
		//DXMAX if non-default and method is not NR
		{"DXMAX",
		 [](const Context & c) {
			 const bool set = c.opt.GetInitRadius() != 0.0 &&
							  c.opt.GetMethod() != EnumValue(OptMethod::StatPt_OptMethod_NR);
			 return set ? Real(c.opt.GetInitRadius()) : std::nullopt;
		 }},
		{"TRUPD",
		 [](const Context & c) {
			 return Flag(c.trustRadius && !c.opt.GetRadiusUpdate(), ".FALSE.");
		 }},
		{"TRMAX",
		 [](const Context & c) {
			 return c.trustRadius && c.opt.GetMaxRadius() != 0.0 ? Real(c.opt.GetMaxRadius())
																 : std::nullopt;
		 }},
		{"TRMIN",
		 [](const Context & c) {
			 const bool set = c.trustRadius && fabs(c.opt.GetMinRadius() - 0.05) > 1e-5;
			 return set ? Real(c.opt.GetMinRadius()) : std::nullopt;
		 }},
		{"IFOLOW",
		 [](const Context & c) {
			 const bool set = c.runType == TypeOfRun::SadPointRun && c.opt.GetModeFollow() != 1;
			 return set ? Int(c.opt.GetModeFollow()) : std::nullopt;
		 }},
		{"STPT", [](const Context & c) { return Flag(c.opt.GetStatPoint()); }},
		{"STSTEP",
		 [](const Context & c) {
			 const bool set = c.opt.GetStatPoint() && fabs(c.opt.GetStatJump() - 0.01) > 1e-5;
			 return set ? Real(c.opt.GetStatJump()) : std::nullopt;
		 }},
		{"HESS",
		 [](const Context & c) {
			 const short hess = c.opt.GetHessMethod();
			 return hess ? Text(GetHessUpdateMethodText((HessUpdateMethod)hess)) : std::nullopt;
		 }},
		{"IHREP", [](const Context & c) { return NonZero(c.opt.GetHessRecalcInterval()); }},
		{"NPRT", [](const Context & c) { return Flag(c.opt.AlwaysPrintOrbs(), "1"); }},
		{"HSSEND", [](const Context & c) { return Flag(c.opt.GetHessEndFlag(), ".t."); }},
	};
	const TypeOfRun runType = IData->Control->GetRunType();
	//first determine wether or not the statpt group needs to be punched
	if ((runType != TypeOfRun::OptimizeRun) && (runType != TypeOfRun::SadPointRun) &&
		(runType != TypeOfRun::G3MP2))
		return; //only punch for optimize and sadpoint runs

	const bool trustRadius = GetMethod() == EnumValue(OptMethod::StatPt_OptMethod_RFO) ||
							 GetMethod() == EnumValue(OptMethod::StatPt_OptMethod_QA);
	File->WriteLine(" $STATPT ", false);
	WriteKeywords(File, keywords, Context{*this, runType, trustRadius});
	File->WriteLine("$END", true);
	//When HESS=READ emit a warning so the user knows they must manually add the $HESS group
	if ((GetHessMethod() == EnumValue(HessUpdateMethod::StatPt_HessUpdateMethod_Read)) ||
		((GetHessMethod() == 0) && (runType == TypeOfRun::SadPointRun))) {
		MessageAlert("You must manually add a $HESS group to the input file!");
		File->WriteLine("! A $HESS group must be manually added to this file!", true);
	}
}
void StatPtGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOStatPtGroupElement));
	snprintf(line, kMaxLineLength, "%f", OptConvergance);
	Ele->addChildElement(CML_convert(MMP_IOSPGOptConvergance), line);
	snprintf(line, kMaxLineLength, "%f", InitTrustRadius);
	Ele->addChildElement(CML_convert(MMP_IOSPGInitTrustRadius), line);
	snprintf(line, kMaxLineLength, "%f", MaxTrustRadius);
	Ele->addChildElement(CML_convert(MMP_IOSPGMaxTrustRadius), line);
	snprintf(line, kMaxLineLength, "%f", MinTrustRadius);
	Ele->addChildElement(CML_convert(MMP_IOSPGMinTrustRadius), line);
	snprintf(line, kMaxLineLength, "%f", StatJumpSize);
	Ele->addChildElement(CML_convert(MMP_IOSPGStatJumpSize), line);
	snprintf(line, kMaxLineLength, "%ld", ModeFollow);
	Ele->addChildElement(CML_convert(MMP_IOSPGModeFollow), line);
	if (GetRadiusUpdate()) Ele->addChildElement(CML_convert(MMP_IOSPGRadiusUpdate), trueXML);
	if (GetStatPoint()) Ele->addChildElement(CML_convert(MMP_IOSPGStatPoint), trueXML);
	snprintf(line, kMaxLineLength, "%d", GetHessMethod());
	Ele->addChildElement(CML_convert(MMP_IOSPGHessMethod), line);
	snprintf(line, kMaxLineLength, "%d", method);
	Ele->addChildElement(CML_convert(MMP_IOSPGMethod), line);
	snprintf(line, kMaxLineLength, "%d", MaxSteps);
	Ele->addChildElement(CML_convert(MMP_IOSPGMaxSteps), line);
	snprintf(line, kMaxLineLength, "%d", nRecalcHess);
	Ele->addChildElement(CML_convert(MMP_IOSPGnRecalcHess), line);
	if (AlwaysPrintOrbs()) Ele->addChildElement(CML_convert(MMP_IOSPGAlwaysPrintOrbs), trueXML);
	if (GetHessEndFlag()) Ele->addChildElement(CML_convert(MMP_IOSPGHessEnd), trueXML);
}
void StatPtGroup::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOStatPtGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IOSPGOptConvergance:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetOptConvergance(temp);
						}
					}
						break;
					case MMP_IOSPGInitTrustRadius:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetInitRadius(temp);
						}
					}
						break;
					case MMP_IOSPGMaxTrustRadius:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetMaxRadius(temp);
						}
					}
						break;
					case MMP_IOSPGMinTrustRadius:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetMinRadius(temp);
						}
					}
						break;
					case MMP_IOSPGStatJumpSize:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							SetStatJump(temp);
						}
					}
						break;
					case MMP_IOSPGModeFollow:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetModeFollow(temp);
						}
					}
						break;
					case MMP_IOSPGRadiusUpdate:
						if (child->getBoolValue(tb))
							SetRadiusUpdate(tb);
						break;
					case MMP_IOSPGStatPoint:
						if (child->getBoolValue(tb))
							SetStatPoint(tb);
						break;
					case MMP_IOSPGHessMethod:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetHessMethod(temp);
						}
					}
						break;
					case MMP_IOSPGMethod:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetMethod(temp);
						}
					}
						break;
					case MMP_IOSPGMaxSteps:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetMaxSteps(temp);
						}
					}
						break;
					case MMP_IOSPGnRecalcHess:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetHessRecalcInterval(temp);
						}
					}
						break;
					case MMP_IOSPGAlwaysPrintOrbs:
						if (child->getBoolValue(tb))
							SetAlwaysPrintOrbs(tb);
						break;
					case MMP_IOSPGHessEnd:
						if (child->getBoolValue(tb))
							SetHessFlag(tb);
						break;
					default:
					{
						LogMessage("Unknown StatPt group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}

