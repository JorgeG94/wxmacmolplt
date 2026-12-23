/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	InputGroupsDFTFragments.cpp

	DFTGroup, EffectiveFragmentsGroup, FMOGroup (and MoleculeData FMO helpers)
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


void DFTGroup::InitData(void) {
	GridSwitch = 3.0e-4;
	Threshold = 1.0e-4;
	Functional = 0;
/*	NumRadialGrids = 96;
	NumThetaGrids = 12;
	NumPhiGrids = 24;
	NumRadialGridsInit = 24;
	NumThetaGridsInit = 8;
	NumPhiGridsInit = 16;
 */
	BitFlags = 0;
	SetAuxFunctions(true);
	SetMethodGrid(true);
}
void DFTGroup::WriteToFile(BufferFile *File, InputData *IData) {
	const GAMESS_SCFType SCFType = IData->Control->GetSCFType();
	//first determine wether or not the DFT group needs to be punched
	if ((SCFType > GAMESS_SCFType::GAMESS_ROHF) || !IData->Control->UseDFT())
		return;               //only punch for HF runtypes (RHF, ROHF, UHF)
	if (MethodGrid()) return; //Only need this group for gridfree method currently
		//Punch the group label
	File->WriteLine(" $DFT ", false);
		//Write out the funtional, and any other optional parameters
		//Method
	if (!MethodGrid()) {	//punch method if it needs to be grid-free
		File->WriteLine("METHOD=GRIDFREE ", false);
	}

	File->WriteLine("$END", true);
}
const char * DFTGroup::GetDFTGridFuncText(DFTFunctionalsGrid type) {
	switch (type) {
		case DFTFunctionalsGrid::DFT_Grid_Slater:
			return "SLATER";
		case DFTFunctionalsGrid::DFT_Grid_Becke:
			return "BECKE";
		case DFTFunctionalsGrid::DFT_Grid_GILL:
			return "GILL";
		case DFTFunctionalsGrid::DFT_Grid_OPTX:
			return "OPTX";
		case DFTFunctionalsGrid::DFT_Grid_PW91X:
			return "PW91X";
		case DFTFunctionalsGrid::DFT_Grid_PBEX:
			return "PBEX";
		case DFTFunctionalsGrid::DFT_Grid_VWN:
			return "VWN";
		case DFTFunctionalsGrid::DFT_Grid_VWN1:
			return "VWN1";
		case DFTFunctionalsGrid::DFT_Grid_PZ81:
			return "PZ81";
		case DFTFunctionalsGrid::DFT_Grid_P86:
			return "P86";
		case DFTFunctionalsGrid::DFT_Grid_LYP:
			return "LYP";
		case DFTFunctionalsGrid::DFT_Grid_PW91C:
			return "PW91C";
		case DFTFunctionalsGrid::DFT_Grid_PBEC:
			return "PBEC";
		case DFTFunctionalsGrid::DFT_Grid_OP:
			return "OP";
		case DFTFunctionalsGrid::DFT_Grid_SVWN:
			return "SVWN";
		case DFTFunctionalsGrid::DFT_Grid_BLYP:
			return "BLYP";
		case DFTFunctionalsGrid::DFT_Grid_BOP:
			return "BOP";
		case DFTFunctionalsGrid::DFT_Grid_BP86:
			return "BP86";
		case DFTFunctionalsGrid::DFT_Grid_GVWN:
			return "GVWN";
		case DFTFunctionalsGrid::DFT_Grid_GPW91:
			return "GPW91";
		case DFTFunctionalsGrid::DFT_Grid_PBEVWN:
			return "PBEVWN";
		case DFTFunctionalsGrid::DFT_Grid_PBEOP:
			return "PBEOP";
		case DFTFunctionalsGrid::DFT_Grid_OLYP:
			return "OLYP";
		case DFTFunctionalsGrid::DFT_Grid_PW91:
			return "PW91";
		case DFTFunctionalsGrid::DFT_Grid_PBE:
			return "PBE";
		case DFTFunctionalsGrid::DFT_Grid_revPBE:
			return "REVPBE";
		case DFTFunctionalsGrid::DFT_Grid_RPBE:
			return "RPBE";
		case DFTFunctionalsGrid::DFT_Grid_PBEsol:
			return "PBESOL";
		case DFTFunctionalsGrid::DFT_Grid_EDF1:
			return "EDF1";
		case DFTFunctionalsGrid::DFT_Grid_HCTH93:
			return "HCTH93";
		case DFTFunctionalsGrid::DFT_Grid_HCTH120:
			return "HCTH120";
		case DFTFunctionalsGrid::DFT_Grid_HCTH147:
			return "HCTH147";
		case DFTFunctionalsGrid::DFT_Grid_HCTH407:
			return "HCTH407";
		case DFTFunctionalsGrid::DFT_Grid_SOGGA:
			return "SOGGA";
		case DFTFunctionalsGrid::DFT_Grid_MOHLYP:
			return "MOHLYP";
		case DFTFunctionalsGrid::DFT_Grid_B97_D:
			return "B97-D";
		case DFTFunctionalsGrid::DFT_Grid_BHHLYP:
			return "BHHLYP";
		case DFTFunctionalsGrid::DFT_Grid_B3PW91:
			return "B3PW91";
		case DFTFunctionalsGrid::DFT_Grid_B3LYP:
			return "B3LYP";
		case DFTFunctionalsGrid::DFT_Grid_B3LYP1:
			return "B3LYP1";
		case DFTFunctionalsGrid::DFT_Grid_B97:
			return "B97";
		case DFTFunctionalsGrid::DFT_Grid_B97_1:
			return "B97-1";
		case DFTFunctionalsGrid::DFT_Grid_B97_2:
			return "B97-2";
		case DFTFunctionalsGrid::DFT_Grid_B97_3:
			return "B97-3";
		case DFTFunctionalsGrid::DFT_Grid_B97_K:
			return "B97-K";
		case DFTFunctionalsGrid::DFT_Grid_B98:
			return "B98";
		case DFTFunctionalsGrid::DFT_Grid_PBE0:
			return "PBE0";
		case DFTFunctionalsGrid::DFT_Grid_X3LYP:
			return "X3LYP";
		case DFTFunctionalsGrid::DFT_Grid_CAMB3LYP:
			return "CAMB3LYP";
		case DFTFunctionalsGrid::DFT_Grid_wB97:
			return "WB97";
		case DFTFunctionalsGrid::DFT_Grid_wB97X:
			return "WB97X";
		case DFTFunctionalsGrid::DFT_Grid_wB97X_D:
			return "WB97X-D";
		case DFTFunctionalsGrid::DFT_Grid_B2PLYP:
			return "B2PLYP";
		case DFTFunctionalsGrid::DFT_Grid_xB97X_2:
			return "XB97X-2";
		case DFTFunctionalsGrid::DFT_Grid_xB97X_2L:
			return "XB97X-2L";
		case DFTFunctionalsGrid::DFT_Grid_VS98:
			return "VS98";
		case DFTFunctionalsGrid::DFT_Grid_PKZB:
			return "PKZB";
		case DFTFunctionalsGrid::DFT_Grid_tHCTH:
			return "tHCTH";
		case DFTFunctionalsGrid::DFT_Grid_tHCTHhyb:
			return "tHCTHhyb";
		case DFTFunctionalsGrid::DFT_Grid_BMK:
			return "BMK";
		case DFTFunctionalsGrid::DFT_Grid_TPSS:
			return "TPSS";
		case DFTFunctionalsGrid::DFT_Grid_TPSSh:
			return "TPSSh";
		case DFTFunctionalsGrid::DFT_Grid_TPSSm:
			return "TPSSm";
		case DFTFunctionalsGrid::DFT_Grid_revTPSS:
			return "REVTPSS";
		case DFTFunctionalsGrid::DFT_Grid_M05:
			return "M05";
		case DFTFunctionalsGrid::DFT_Grid_M05_2X:
			return "M05-2X";
		case DFTFunctionalsGrid::DFT_Grid_M06:
			return "M06";
		case DFTFunctionalsGrid::DFT_Grid_M06_L:
			return "M06-L";
		case DFTFunctionalsGrid::DFT_Grid_M06_2X:
			return "M06-2X";
		case DFTFunctionalsGrid::DFT_Grid_M06_HF:
			return "M06-HF";
		case DFTFunctionalsGrid::DFT_Grid_M08_HX:
			return "M08-HX";
		case DFTFunctionalsGrid::DFT_Grid_M08_SO:
			return "M08-SO";
		default:
			LogMessage("Invalid DFT Grid functional in GetDFTGridFuncText");
	}
	return "invalid";
}
const char * DFTGroup::GetDFTGridFreeFuncText(DFTFunctionalsGridFree type) {
	switch (type) {
		case DFTFunctionalsGridFree::DFT_GridFree_XALPHA:
			return "XALPHA";
		case DFTFunctionalsGridFree::DFT_GridFree_Slater:
			return "SLATER";
		case DFTFunctionalsGridFree::DFT_GridFree_Becke:
			return "BECKE";
		case DFTFunctionalsGridFree::DFT_GridFree_Depristo:
			return "DEPRISTO";
		case DFTFunctionalsGridFree::DFT_GridFree_CAMA:
			return "CAMA";
		case DFTFunctionalsGridFree::DFT_GridFree_HALF:
			return "HALF";
		case DFTFunctionalsGridFree::DFT_GridFree_VWN:
			return "VWN";
		case DFTFunctionalsGridFree::DFT_GridFree_PWLOC:
			return "PWLOC";
		case DFTFunctionalsGridFree::DFT_GridFree_LYP:
			return "LYP";
		case DFTFunctionalsGridFree::DFT_GridFree_BVWN:
			return "BVWN";
		case DFTFunctionalsGridFree::DFT_GridFree_BLYP:
			return "BLYP";
		case DFTFunctionalsGridFree::DFT_GridFree_BPWLOC:
			return "BPWLOC";
		case DFTFunctionalsGridFree::DFT_GridFree_B3LYP:
			return "B3LYP";
		case DFTFunctionalsGridFree::DFT_GridFree_CAMB:
			return "CAMB";
		case DFTFunctionalsGridFree::DFT_GridFree_XVWN:
			return "XVWN";
		case DFTFunctionalsGridFree::DFT_GridFree_XPWLOC:
			return "XPWLOC";
		case DFTFunctionalsGridFree::DFT_GridFree_SVWN:
			return "SVWN";
		case DFTFunctionalsGridFree::DFT_GridFree_SPWLOC:
			return "SPWLOC";
		case DFTFunctionalsGridFree::DFT_GridFree_WIGNER:
			return "WIGNER";
		case DFTFunctionalsGridFree::DFT_GridFree_WS:
			return "WS";
		case DFTFunctionalsGridFree::DFT_GridFree_WIGEXP:
			return "WIGEXP";
		default:
			LogMessage("Invalid DFT func in GetDFTGridFreeText");
	}
	return "invalid";
}

const char * DFTGroup::GetFunctionalText(void) const {
	short temp = Functional;
	if (temp <= 0) temp = 1;
	if (MethodGrid()) {
		return GetDFTGridFuncText((DFTFunctionalsGrid) temp);
	} else {	//Grid-free functional list is fairly different
		return GetDFTGridFreeFuncText((DFTFunctionalsGridFree) temp);
	}
	return NULL;
}
short DFTGroup::SetFunctional(std::string_view DFT_Type) {
	if (MethodGrid()) {
		for (int i = EnumValue(DFTFunctionalsGrid::invalidDFTGrid) + 1;
			 i < EnumValue(DFTFunctionalsGrid::NumberGRIDDFTFuncs); i++) {
			if (mmp::deck::IsKeyword(DFT_Type, GetDFTGridFuncText((DFTFunctionalsGrid)i))) {
				SetFunctional(static_cast<short>(i));
				break;
			}
		}
	} else {
		for (int i = EnumValue(DFTFunctionalsGridFree::invalidDFTGridFreeType) + 1;
			 i < EnumValue(DFTFunctionalsGridFree::NumberDFTGridFreeFuncs); i++) {
			if (mmp::deck::IsKeyword(DFT_Type, GetDFTGridFreeFuncText((DFTFunctionalsGridFree)i))) {
				SetFunctional(static_cast<short>(i));
				break;
			}
		}
	}
	return GetFunctional();
}
short DFTGroup::SetFunctional(short newvalue) {
	if (MethodGrid()) {
		if ((newvalue > 0) && (newvalue < EnumValue(DFTFunctionalsGrid::NumberGRIDDFTFuncs)))
			Functional = newvalue;
	} else if ((newvalue > 0) &&
			   (newvalue < EnumValue(DFTFunctionalsGridFree::NumberDFTGridFreeFuncs)))
		Functional = newvalue;
	return Functional;
}
void DFTGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IODFTGroupElement));
	Ele->addBoolAttribute(CML_convert(MMP_IODFTGridMethod), MethodGrid());
	snprintf(line, kMaxLineLength, "%f", GridSwitch);
	Ele->addChildElement(CML_convert(MMP_IODFTGGridSwitch), line);
	snprintf(line, kMaxLineLength, "%f", Threshold);
	Ele->addChildElement(CML_convert(MMP_IODFTThreshold), line);
	Ele->addChildElement(CML_convert(MMP_IODFTFunctional), GetFunctionalText());
/*	snprintf(line, kMaxLineLength, "%d", NumRadialGrids);
	Ele->addChildElement(CML_convert(MMP_IODFTNumRadialGrids), line);
	snprintf(line, kMaxLineLength, "%d", NumThetaGrids);
	Ele->addChildElement(CML_convert(MMP_IODFTNumThetaGrids), line);
	snprintf(line, kMaxLineLength, "%d", NumPhiGrids);
	Ele->addChildElement(CML_convert(MMP_IODFTNumPhiGrids), line);
	snprintf(line, kMaxLineLength, "%d", NumRadialGridsInit);
	Ele->addChildElement(CML_convert(MMP_IODFTNumRadialGridsInit), line);
	snprintf(line, kMaxLineLength, "%d", NumThetaGridsInit);
	Ele->addChildElement(CML_convert(MMP_IODFTNumThetaGridsInit), line);
	snprintf(line, kMaxLineLength, "%d", NumPhiGridsInit);
	Ele->addChildElement(CML_convert(MMP_IODFTNumPhiGridsInit), line);
 */
	if (GetAuxFunctions()) Ele->addChildElement(CML_convert(MMP_IODFTGetAuxFunctions), trueXML);
	if (GetThree()) Ele->addChildElement(CML_convert(MMP_IODFTThree), trueXML);
}
void DFTGroup::ReadXML(XMLElement * parent) {
	bool boolResult;
	if (parent->getAttributeValue(CML_convert(MMP_IODFTGridMethod), boolResult))
		SetMethodGrid(boolResult);
	XMLElementList children = parent->getChildren(); 
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IODFTGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IODFTGGridSwitch:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							GridSwitch = temp;
						}
					}
						break;
					case MMP_IODFTThreshold:
					{
						double temp;
						if (child->getDoubleValue(temp)) {
							Threshold = temp;
						}
					}
						break;
					case MMP_IODFTFunctional:
					{
						const char * v = child->getValue();
						if (v)
							SetFunctional(v);
					}
						break;
/*					case MMP_IODFTNumRadialGrids:
					{
						long temp;
						if (child->getLongValue(temp)) {
							NumRadialGrids = temp;
						}
					}
						break;
					case MMP_IODFTNumThetaGrids:
					{
						long temp;
						if (child->getLongValue(temp)) {
							NumThetaGrids = temp;
						}
					}
						break;
					case MMP_IODFTNumPhiGrids:
					{
						long temp;
						if (child->getLongValue(temp)) {
							NumPhiGrids = temp;
						}
					}
						break;
					case MMP_IODFTNumRadialGridsInit:
					{
						long temp;
						if (child->getLongValue(temp)) {
							NumRadialGridsInit = temp;
						}
					}
						break;
					case MMP_IODFTNumThetaGridsInit:
					{
						long temp;
						if (child->getLongValue(temp)) {
							NumThetaGridsInit = temp;
						}
					}
						break;
					case MMP_IODFTNumPhiGridsInit:
					{
						long temp;
						if (child->getLongValue(temp)) {
							NumPhiGridsInit = temp;
						}
					}
						break;
 */
					case MMP_IODFTGetAuxFunctions:
						if (child->getBoolValue(tb))
							SetAuxFunctions(tb);
						break;
					case MMP_IODFTThree:
						if (child->getBoolValue(tb))
							SetThree(tb);
						break;
					default:
					{
						LogMessage("Unknown DFT group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
const char * EffectiveFragmentsGroup::ConvertCoordToText(int t) {
	switch (t) {
		case 0:
			return "CART";
		case 1:
			return "INT";
	}
	return "invalid";
}
const char * EffectiveFragmentsGroup::ConvertPolMethodToText(EFRAG_PolMethods t) {
	switch (t) {
		case EFRAG_PolMethods::FRGSCF_PolMethod:
			return "FRGSCF";
		case EFRAG_PolMethods::SCF_PolMethod:
			return "SCF";
		default:
			LogMessage("Invalid Pol Method in ConvertPolMethodToText");
	}
	return "invalid";
}
const char * EffectiveFragmentsGroup::ConvertPositionMethodToText(EFRAG_PositionTypes t) {
	switch (t) {
		case EFRAG_PositionTypes::Optimize_Position:
			return "OPTIMIZE";
		case EFRAG_PositionTypes::Fixed_Position:
			return "FIXED";
		case EFRAG_PositionTypes::EFOPT_Position:
			return "EFOPT";
		default:
			LogMessage("Invalid position method in ConvertPositionMethodToText");
	}
	return "invalid";
}
bool EffectiveFragmentsGroup::SetCoordinatesType(std::string_view tag) {
	if (mmp::deck::IsKeyword(tag, ConvertCoordToText(0))) {
		UseCartesianCoordinates(true);
		return true;
	} else if (mmp::deck::IsKeyword(tag, ConvertCoordToText(1))) {
		UseInternalCoordinates(true);
		return true;
	}
	return false;
}
bool EffectiveFragmentsGroup::SetPolMethod(std::string_view tag) {
	for (int i = EnumValue(EFRAG_PolMethods::FRGSCF_PolMethod);
		 i < EnumValue(EFRAG_PolMethods::NumEFragPolMethods); i++) {
		if (mmp::deck::IsKeyword(tag, ConvertPolMethodToText((EFRAG_PolMethods)i))) {
			PolMethod((EFRAG_PolMethods) i);
			return true;
		}
	}
	return false;
}
bool EffectiveFragmentsGroup::SetPositionType(std::string_view tag) {
	for (int i = EnumValue(EFRAG_PositionTypes::Optimize_Position);
		 i < EnumValue(EFRAG_PositionTypes::NumEFragPositionTypes); i++) {
		if (mmp::deck::IsKeyword(tag, ConvertPositionMethodToText((EFRAG_PositionTypes)i))) {
			PositionMethod((EFRAG_PositionTypes) i);
			return true;
		}
	}
	return false;
}
void EffectiveFragmentsGroup::WriteXML(XMLElement * parent) const {
	//This group is only needed if there are non-default values
	if (UseInternalCoordinates() || !PolMethodIsDefault() || !PositionIsDefault() ||
		(MaxMOs >= 0) || (NumBufferMOs >= 0) || (MaxBasisFuncs>=0)) {

		XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOEFPGroupElement));
		if (UseInternalCoordinates())
			Ele->addAttribute(CML_convert(MMP_IOEFPCoordType), GetGAMESSCoordText());
		if (!PolMethodIsDefault())
			Ele->addAttribute(CML_convert(MMP_IOEFPPolMethod), ConvertPolMethodToText(PolMethod()));
		if (!PositionIsDefault())
			Ele->addAttribute(CML_convert(MMP_IOEFPPosition), ConvertPositionMethodToText(PositionMethod()));
		if (MaxMOs >= 0)
			Ele->addAttribute(CML_convert(MMP_IOEFPMaxMOs), MaxMOs);
		if (MaxBasisFuncs >= 0)
			Ele->addAttribute(CML_convert(MMP_IOEFPMaxBasisFuncs), MaxBasisFuncs);
		if (NumBufferMOs >= 0)
			Ele->addAttribute(CML_convert(MMP_IOEFPNumBufferMOs), NumBufferMOs);
	}
}
void EffectiveFragmentsGroup::ReadXML(XMLElement * parent) {
	const char * u = parent->getAttributeValue(CML_convert(MMP_IOEFPCoordType));
	if (u) {
		SetCoordinatesType(u);
	}
	u = parent->getAttributeValue(CML_convert(MMP_IOEFPPolMethod));
	if (u) {
		SetPolMethod(u);
	}
	u = parent->getAttributeValue(CML_convert(MMP_IOEFPPosition));
	if (u) {
		SetPositionType(u);
	}
	parent->getAttributeValue(CML_convert(MMP_IOEFPMaxMOs), MaxMOs);
	parent->getAttributeValue(CML_convert(MMP_IOEFPMaxBasisFuncs), MaxBasisFuncs);
	parent->getAttributeValue(CML_convert(MMP_IOEFPNumBufferMOs), NumBufferMOs);
}

void FMOGroup::WriteToFile(BufferFile *File, MoleculeData * MainData) {
	if (!IsFMOActive()) return;
	
	//Punch the group label
	File->WriteLine("!!!! Warning: FMO input is incomplete - you must complete by hand.", true);
	File->WriteLine(" $FMO ", false);

	File->WriteLine(mmp::Format("NFRAG=%ld ", GetNumberFragments()), false);
	
	//INDAT array
	MainData->WriteINDAT(File);
	
	File->WriteLine(" $END", true);
}
void MoleculeData::WriteINDAT(BufferFile * Buffer) {
	if (FMOFragmentIds.size() > 0) {
		Buffer->WriteLine("INDAT(1)=", false);
		if (InputOptions->FMO.UseFragmentINDAT()) { //group by fragment
			for (long ifrag=1; ifrag<=InputOptions->FMO.GetNumberFragments(); ifrag++) {
				Buffer->WriteLine(" 0,",true);
				Buffer->WriteLine("        ", false);
				for (long iatom=0; iatom<static_cast<long>(FMOFragmentIds.size()); iatom++) {
					if (FMOFragmentIds[iatom] == ifrag) {
						Buffer->WriteLine(mmp::Format(" %ld,", iatom+1), false);
						//Now see how many atoms in a row are assigned to the same fragment
						long jatom=0;
						for (; (iatom+jatom+1)<static_cast<long>(FMOFragmentIds.size()); jatom++) {
							if (FMOFragmentIds[iatom+jatom+1] != ifrag) break;
						}
						if (jatom>1) {
							Buffer->WriteLine(mmp::Format(" -%ld,", iatom+jatom+1), false);
							iatom+=jatom;
						}
					}
				}
			}
			Buffer->WriteLine(" 0",true);
		} else {	//ordered by atom number
			for (long iatom=0; iatom<(static_cast<long>(FMOFragmentIds.size()) - 1); iatom++) {
				Buffer->WriteLine(mmp::Format(" %ld,", FMOFragmentIds[iatom]), false);
			}
			Buffer->WriteLine(mmp::Format(" %ld", FMOFragmentIds[FMOFragmentIds.size()-1]), true);
		}
	}
}
void FMOGroup::WriteXML(XMLElement * parent, MoleculeData * MainData) const {
	//This group is only needed if there are non-default values
	if (IsFMOActive() || (GetNumberFragments()>1)) {
		
		XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOFMOGroupElement));
		Ele->addBoolAttribute(CML_convert(MMP_IOFMOActiveFlag), IsFMOActive());
		Ele->addBoolAttribute(CML_convert(MMP_IOFMOOutputStyleFlag), UseFragmentINDAT());
		char line[kMaxLineLength];
		snprintf(line, kMaxLineLength, "%ld", GetNumberFragments());
		Ele->addChildElement(CML_convert(MMP_IOFMONumFragments), line);
	//	snprintf(line, kMaxLineLength, "%ld", Newfunction());
	//	Ele->addChildElement(CML_convert(MMP_IOFMONBODY), line);
		
		MainData->WriteFMOIdsToXML(Ele);
	}
}
void FMOGroup::ReadXML(XMLElement * parent, MoleculeData * MainData) {
	bool tb;
	if (parent->getAttributeValue(CML_convert(MMP_IOFMOActiveFlag), tb)) FMOActive(tb);
	if (parent->getAttributeValue(CML_convert(MMP_IOFMOOutputStyleFlag), tb)) UseFragmentINDAT(tb);
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOFMOGroupNS item;
			CML_Element cmlitem;
			if (child && CML_convert(child->getName(), item)) {
				switch (item) {
					case MMP_IOFMONumFragments:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetNumberFragments(temp);
						}
					}
						break;
					default:
					{
						LogMessage("Unknown FMO group CML element: %s", child->getName());
					}
				}
			} else if (child && CML_convert(child->getName(), cmlitem)) {
				MainData->ReadFMOIdsFromXML(child);
			}
		}
	}
}
void MoleculeData::WriteFMOIdsToXML(XMLElement * parent) {
	if (FMOFragmentIds.size() > 0) {
		std::ostringstream buf;
		for (unsigned int i=0; i<FMOFragmentIds.size(); i++) buf << FMOFragmentIds[i] << " ";
		XMLElement * map = parent->addChildElement(CML_convert(ArrayElement),
												   buf.str().c_str());
		map->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		map->addAttribute(CML_convert(titleAttr), CML_convert(MMP_IOFMOFramentArray));
		map->addAttribute(CML_convert(sizeAttr), FMOFragmentIds.size());
	}
}
void MoleculeData::ReadFMOIdsFromXML(XMLElement * item) {
	const char * attr = item->getAttributeValue(CML_convert(titleAttr));
	MMP_IOFMOGroupNS title;
	if (CML_convert(attr, title)) {
		if (title == MMP_IOFMOFramentArray) {
			long size;
			if (item->getAttributeValue(CML_convert(sizeAttr), size)) {
				const char * val = item->getValue();
				//Each id takes at least a character, so a larger size is wrong.
				if (size < 0 || (size > 0 && (!val || static_cast<size_t>(size) > strlen(val))))
					throw DataError();
				FMOFragmentIds.reserve(size);
				int nchar, pos = 0;
				for (int i=0; i<size; i++) {
					long is;
					if (!val || sscanf(&(val[pos]), "%ld%n", &is, &nchar) != 1) throw DataError();
					FMOFragmentIds.push_back(is);
					pos += nchar;
				}
			}
		}
	}
}

