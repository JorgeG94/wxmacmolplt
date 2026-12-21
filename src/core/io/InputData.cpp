/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	еееееееееееееееееееееееееееееееееееееееее
	InputData.cpp

	Class member functions related to InputData
	Brett Bode - February 1996
	Changed InputeFileData uses to BufferFile calls 8-97
*/

#include "Globals.h"
#include "InputData.h"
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
#include <cctype>
#include <sstream>


//InputData functions
InputData::InputData(void) :
	//Always create Control, System, Basis, Data, StatPt, Guess and SCF groups
	Control(new ControlGroup), System(new SystemGroup), Basis(new BasisGroup),
	Data(new DataGroup), Guess(new GuessGroup), SCF(new SCFGroup), StatPt(new StatPtGroup) {
}

namespace {
/// A new group copied from the one in from, or null when from is null.
template <class Group>
std::unique_ptr<Group> CloneGroup(const std::unique_ptr<Group> & from) {
	return from ? std::unique_ptr<Group>(new Group(from.get())) : std::unique_ptr<Group>();
}
}

InputData::InputData(const InputData & other) :
	Control(CloneGroup(other.Control)), System(CloneGroup(other.System)),
	Basis(CloneGroup(other.Basis)), Data(CloneGroup(other.Data)),
	Guess(CloneGroup(other.Guess)), SCF(CloneGroup(other.SCF)),
	MP2(CloneGroup(other.MP2)), Hessian(CloneGroup(other.Hessian)),
	StatPt(CloneGroup(other.StatPt)) {
	DFT = other.DFT;
	EFP = other.EFP;
	FMO = other.FMO;
}

InputData & InputData::operator=(const InputData & other) {
	if (this != &other) {
		InputData copy(other);	// copy first: nothing changes if a copy throws
		Control = std::move(copy.Control);
		System = std::move(copy.System);
		Basis = std::move(copy.Basis);
		Data = std::move(copy.Data);
		Guess = std::move(copy.Guess);
		SCF = std::move(copy.SCF);
		MP2 = std::move(copy.MP2);
		Hessian = std::move(copy.Hessian);
		StatPt = std::move(copy.StatPt);
		DFT = copy.DFT;
		EFP = copy.EFP;
		FMO = copy.FMO;
	}
	return *this;
}

InputData::~InputData(void) = default;

void InputData::WriteXML(XMLElement * parent, MoleculeData * p) const {
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_InputOptionsElement));
	
	if (Control) {
		Control->WriteXML(Ele);
	}
	if (System) {
		System->WriteXML(Ele);
	}
	if (Basis) {
		Basis->WriteXML(Ele);
	}
	if (Data) {
		Data->WriteXML(Ele);
	}
	if (Guess) {
		Guess->WriteXML(Ele);
	}
	if (SCF) {
		SCF->WriteXML(Ele);
	}
	if (MP2) {
		MP2->WriteXML(Ele);
	}
	if (Hessian) {
		Hessian->WriteXML(Ele);
	}
	if (StatPt) {
		StatPt->WriteXML(Ele);
	}
	DFT.WriteXML(Ele);
	EFP.WriteXML(Ele);
	FMO.WriteXML(Ele, p);
}
void InputData::ReadXML(XMLElement * parent, MoleculeData * p) {
	XMLElementList * ipxml = parent->getChildren();
	if (ipxml) {
		if (ipxml->length() > 0) {
			XMLElement * ipx = ipxml->item(0);
			if (ipx) {
				if (!strcmp(ipx->getName(),CML_convert(MMP_InputOptionsElement))) {
					XMLElementList * children = ipx->getChildren();
					if (children) {
						for (int i=0; i<children->length(); i++) {
							XMLElement * child = children->item(i);
							MMP_InputOptionsNS IOchild;
							if (CML_convert(child->getName(), IOchild)) {
								switch (IOchild) {
									case MMP_IOControlGroupElement:
										if (!Control) Control.reset(new ControlGroup);
										Control->ReadXML(child);
										break;
									case MMP_IOSystemGroupElement:
										if (!System) System.reset(new SystemGroup);
										System->ReadXML(child);
										break;
									case MMP_IOBasisGroupElement:
										if (!Basis) Basis.reset(new BasisGroup);
										Basis->ReadXML(child);
										break;
									case MMP_IODataGroupElement:
										if (!Data) Data.reset(new DataGroup);
										Data->ReadXML(child);
										break;
									case MMP_IOGuessGroupElement:
										if (!Guess) Guess.reset(new GuessGroup);
										Guess->ReadXML(child);
										break;
									case MMP_IOSCFGroupElement:
										if (!SCF) SCF.reset(new SCFGroup);
										SCF->ReadXML(child);
										break;
									case MMP_IOMP2GroupElement:
										if (!MP2) MP2.reset(new MP2Group);
										MP2->ReadXML(child);
										break;
									case MMP_IOHessianGroupElement:
										if (!Hessian) Hessian.reset(new HessianGroup);
										Hessian->ReadXML(child);
										break;
									case MMP_IOStatPtGroupElement:
										if (!StatPt) StatPt.reset(new StatPtGroup);
										StatPt->ReadXML(child);
										break;
									case MMP_IODFTGroupElement:
										DFT.ReadXML(child);
										break;
									case MMP_IOEFPGroupElement:
										EFP.ReadXML(child);
										break;
									case MMP_IOFMOGroupElement:
										FMO.ReadXML(child, p);
										break;
									default:
									{
										LogMessage("Unknown CML element: %s", child->getName());
									}
								}
							}
						}
						delete children;
					}
				}
			}
		}
		delete ipxml;
	}
}

long MoleculeData::GetNumElectrons(void) const {
	long result=cFrame->GetNumElectrons();
	if (InputOptions && InputOptions->Control) result -= InputOptions->Control->GetCharge();
	return result;
}
short MoleculeData::GetMultiplicity(void) const {
	short result=1;
	if (InputOptions && InputOptions->Control) result = InputOptions->Control->GetMultiplicity();
	return result;
}
InputData * MoleculeData::GetInputData(void) {
	if (!InputOptions) InputOptions.reset(new InputData);
	return InputOptions.get();
}
InputData * MoleculeData::SetInputData(InputData * NewData) {
	std::unique_ptr<InputData> copy(new InputData(*NewData));	// before the old one goes: NewData may be it
	InputOptions = std::move(copy);
	return InputOptions.get();
}
