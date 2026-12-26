/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	InputGroupsDataGuess.cpp

	DataGroup and GuessGroup: $DATA and $GUESS/$VEC groups, XML and deck output
	Split out of InputData.cpp; the code is unchanged.
*/

#include "Globals.h"
#include "InputData.h"
#include "InputDataKeywords.h"
#include "MoleculeData.h"
#include "StringFormat.h"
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


		// Data Group member functions
DataGroup::DataGroup(void) {
	InitData();
}
void DataGroup::InitData(void) {
	Title.clear();
	Coord = CoordinateType::invalidCoordinateType;
	NumZVar = 0;
	PointGroup = 1;
	PGroupOrder = Options = 0;
	SetUseSym(true);
}
short DataGroup::SetPointGroup(GAMESSPointGroup NewPGroup) {
	if ((NewPGroup < GAMESSPointGroup::invalidPGroup) ||
		(NewPGroup >= GAMESSPointGroup::NumberGAMESSPointGroups))
		return -1;

	PointGroup = static_cast<char>(NewPGroup);
	return PointGroup;
}
const char * DataGroup::GetGAMESSPointGroupText(GAMESSPointGroup p) {
	switch (p) {
		case GAMESSPointGroup::GAMESS_C1:
			return "C1";
		case GAMESSPointGroup::GAMESS_CS:
			return "CS";
		case GAMESSPointGroup::GAMESS_CI:
			return "CI";
		case GAMESSPointGroup::GAMESS_CNH:
			return "CNH";
		case GAMESSPointGroup::GAMESS_CNV:
			return "CNV";
		case GAMESSPointGroup::GAMESS_CN:
			return "CN";
		case GAMESSPointGroup::GAMESS_S2N:
			return "S2N";
		case GAMESSPointGroup::GAMESS_DND:
			return "DND";
		case GAMESSPointGroup::GAMESS_DNH:
			return "DNH";
		case GAMESSPointGroup::GAMESS_DN:
			return "DN";
		case GAMESSPointGroup::GAMESS_TD:
			return "TD";
		case GAMESSPointGroup::GAMESS_TH:
			return "TH";
		case GAMESSPointGroup::GAMESS_T:
			return "T";
		case GAMESSPointGroup::GAMESS_OH:
			return "OH";
		case GAMESSPointGroup::GAMESS_O:
			return "O";
		default:
			LogMessage("Unknown point group in GetGAMESSPointGroupText");
	}
	return "invalid";
}
short DataGroup::SetPointGroup(std::string_view GroupText) {
	GAMESSPointGroup NewPGroup = GAMESSPointGroup::invalidPGroup;
	std::string name(GroupText); //rewritten below to the generic name, order N

	for (std::size_t i = 0; i < 5 && i < name.size(); i++) {
		if ((name[i] > 96) && (name[i] < 123)) name[i] = name[i] - 32;
	}
	if (std::toupper(static_cast<unsigned char>(name[0])) == 'S') {
		//S2n: the order is the third character, absent in a short name
		PGroupOrder = (name.size() > 2 ? name[2] : '\0') - 48;
		if (name.size() > 2) name[2] = 'N';
	} else {
		std::size_t i = 0;
		while (i < name.size() && (name[i] != ' ')) {
			if (isdigit(static_cast<unsigned char>(name[i])) && (name[i] != '1')) {
				PGroupOrder = name[i] - 48; //single digit coverted to decimal digit
				name[i] = 'N';
			}
			i++;
		}
	}

	for (int i = 1; i < EnumValue(GAMESSPointGroup::NumberGAMESSPointGroups); i++) {
		if (mmp::deck::IsKeyword(name, GetGAMESSPointGroupText((GAMESSPointGroup)i))) {
			NewPGroup = (GAMESSPointGroup) i;
			break;
		}
	}
	if (NewPGroup == GAMESSPointGroup::invalidPGroup) return 0;

	PointGroup = static_cast<char>(NewPGroup);
	return PointGroup;
}
short DataGroup::SetPointGroupOrder(short NewOrder) {
	if (NewOrder > 0) PGroupOrder = NewOrder;
	return PGroupOrder;
}
short DataGroup::SetTitle(std::string_view NewTitle) {
	Title.clear();

	long length = static_cast<long>(NewTitle.size());

	long TitleStart = 0, TitleEnd = length - 1, i, j;
	//Strip blanks of both ends of title
	while ((TitleStart < length) && (NewTitle[TitleStart] <= ' ')) TitleStart++;
	while ((TitleEnd > 0) && (NewTitle[TitleEnd] <= ' ')) TitleEnd--;
	length = TitleEnd - TitleStart + 1;

	if (length <= 0) return 0;
	if (length > 132) return -1;	//Title card is limited to one line

	j=0;
	for (i=TitleStart; i<=TitleEnd; i++) {
		if ((NewTitle[i] == '\n')||(NewTitle[i] == '\r')) break;
		Title += NewTitle[i];
		j++;
	}
	return j;
}
const char * DataGroup::GetTitle(void) const {
	return Title.empty() ? NULL : Title.c_str();
}
CoordinateType DataGroup::GetCoordType(void) const { return Coord; }
const char * DataGroup::GetCoordTypeText(CoordinateType t) {
	switch (t) {
		case CoordinateType::UniqueCoordType:
			return "UNIQUE";
		case CoordinateType::HINTCoordType:
			return "HINT";
		case CoordinateType::CartesianCoordType:
			return "CART";
		case CoordinateType::ZMTCoordType:
			return "ZMT";
		case CoordinateType::ZMTMPCCoordType:
			return "ZMTMPC";
		default:
			LogMessage("Unknown coord type in GetCoordTypeText");
	}
	return "invalid";
}
CoordinateType DataGroup::SetCoordType(std::string_view CoordText) {
	CoordinateType NewCoord = CoordinateType::invalidCoordinateType;
	for (int i = 1; i < EnumValue(CoordinateType::NumberCoordinateTypes); i++) {
		if (mmp::deck::IsKeyword(CoordText, GetCoordTypeText((CoordinateType)i))) {
			NewCoord = (CoordinateType) i;
			break;
		}
	}
	if (NewCoord <= CoordinateType::invalidCoordinateType)
		return CoordinateType::invalidCoordinateType;
	Coord = NewCoord;
	return Coord;
}
CoordinateType DataGroup::SetCoordType(CoordinateType NewType) {
	if ((NewType < CoordinateType::UniqueCoordType) ||
		(NewType >= CoordinateType::NumberCoordinateTypes))
		return CoordinateType::invalidCoordinateType;
	Coord = NewType;
	return Coord;
}
bool DataGroup::SetUnits(bool NewType) {
	if (Options & 1) Options -= 1;
	if (NewType) Options += 1;
	return GetUnits();
}
int DataGroup::SetUnitsFromText(std::string_view u) {
	int rval = -1;
	if (mmp::deck::IsKeyword(u, "ANGS")) {
		SetUnits(false);
		rval = 0;
	} else if (mmp::deck::IsKeyword(u, "BOHR")) {
		SetUnits(true);
		rval = 1;
	}
	return rval;
}
bool DataGroup::SetUseSym(bool State) {
	if (Options & (1<<1)) Options -= (1<<1);
	if (State) Options += (1<<1);
	return GetUseSym();
}
short DataGroup::SetNumZVar(short NewNum) {
	if (NewNum<0) return -1;	//bad number
	NumZVar = NewNum;
	return NumZVar;
}
void DataGroup::WriteToFile(BufferFile *File, MoleculeData * MainData, WinPrefs * Prefs, long BasisTest) {
	Frame * cFrame = MainData->GetCurrentFramePtr();
	BasisSet * lBasis = MainData->GetBasisSet();
	BasisTest = BasisTest && lBasis;	//Make sure there really is a basis set defined
	float unitConversion = 1.0f;
	if (MainData->InputOptions->Data->GetUnits()) unitConversion = kAng2BohrConversion;
		//Punch the group label
	//Check the number of ab initio atoms. If zero and we have effective fragments force
	//Coord = fragonly
	long abInitioCount=0, fragAtomCount=0;
	for (long iatom=0; iatom<cFrame->GetNumAtoms(); iatom++) {
		if (cFrame->Atoms[iatom].IsEffectiveFragment()) fragAtomCount++;
		else abInitioCount++;
	}
	if ((abInitioCount==0)&&(fragAtomCount>0))
		File->WriteLine(" $CONTRL COORD=FRAGONLY $END", true);
	File->WriteLine(" $DATA ", true);
		//title
	if (Title.empty()) File->WriteLine("Title goes here", true);
	else File->WriteLine(Title.c_str(), true);
		//Point Group
	if ((GetPointGroup() > GAMESSPointGroup::GAMESS_CI) &&
		(GetPointGroup() < GAMESSPointGroup::GAMESS_TD)) {
		File->WriteLine(mmp::Format("%s %d", GetPointGroupText(), PGroupOrder), true);
	} else
		File->WriteLine(GetPointGroupText(), true);
	if ((PointGroup!=0)&&(PointGroup!=1)) File->WriteLine("", true);
	if (! MainData->InputOptions->FMO.IsFMOActive()) {
			//coordinates
			if (Coord == CoordinateType::ZMTCoordType) { //"normal" style z-matrix
				Internals * IntCoords = MainData->GetInternalCoordinates();
				if (!IntCoords) {
					MainData->InitializeInternals();
					IntCoords = MainData->GetInternalCoordinates();
				}
				if (IntCoords) IntCoords->WriteCoordinatesToFile(File, MainData, Prefs);
			} else if (Coord == CoordinateType::ZMTMPCCoordType) {
				Internals * IntCoords = MainData->GetInternalCoordinates();
				if (!IntCoords) {
					MainData->InitializeInternals();
					IntCoords = MainData->GetInternalCoordinates();
				}
				if (IntCoords) IntCoords->WriteMPCZMatCoordinatesToFile(File, MainData, Prefs);
			} else {
				if (Coord <= CoordinateType::UniqueCoordType)
					MainData->GenerateSymmetryUniqueAtoms(1.0E-3);
				for (int iatom = 0; iatom < cFrame->GetNumAtoms(); iatom++) {
					if (!cFrame->Atoms[iatom].IsEffectiveFragment()) {
						if ((Coord > CoordinateType::UniqueCoordType) ||
							(cFrame->Atoms[iatom].IsSymmetryUnique())) {
							const std::string AtomLabel =
								Prefs->GetAtomLabel(cFrame->Atoms[iatom].GetType() - 1);
							File->WriteLine(
								mmp::Format("%s   %5.1f  %10.5f  %10.5f  %10.5f", AtomLabel.c_str(),
											(float)(cFrame->Atoms[iatom].GetType()),
											cFrame->Atoms[iatom].Position.x * unitConversion,
											cFrame->Atoms[iatom].Position.y * unitConversion,
											cFrame->Atoms[iatom].Position.z * unitConversion),
								true);
							if (BasisTest) lBasis->WriteBasis(File, iatom);
						}
					}
				}
			}
	} else {
		//For FMO runs instead of the coordinates emit one line per atom type
		//First determine the list of unique atom types
		std::vector<int>	atomTypes;
		for (long i=0; i<cFrame->GetNumAtoms(); i++) {
			bool unique=true;
			int atomT = cFrame->Atoms[i].GetType();
			for (int j=0; j<static_cast<int>(atomTypes.size()); j++) {
				if (atomTypes[j] == atomT) {
					unique = false;
					break;
				}
			}
			if (unique) atomTypes.push_back(atomT);
		}
		for (int i=0; i<static_cast<int>(atomTypes.size()); i++) {
			const std::string AtomLabel = Prefs->GetAtomLabel(atomTypes[i]-1);
			// the position is unnescessary, these are here to generate the basis set only.
			File->WriteLine(mmp::Format("%s   %d", AtomLabel.c_str(), atomTypes[i]), true);
		}
	}
	
	File->WriteLine(" $END", true);
	if (NumZVar) {	//punch out the current connectivity in a $ZMAT group
		Internals * IntCoords = MainData->GetInternalCoordinates();
		if (IntCoords) IntCoords->WriteZMATToFile(File);
	}
	if (fragAtomCount > 0) {	//Now add on any effective fragments
		File->WriteLine(" $EFRAG ", true);
		File->WriteLine("COORD=CART", true);

		long last_frag = 0;
		long curr_frag;
		long atomsWritten=0, HydrogenIndex=2;
		const char *frag_name;
		for (int iatom=0; iatom<cFrame->GetNumAtoms(); iatom++) {
			if (cFrame->Atoms[iatom].IsEffectiveFragment()) {
				curr_frag = cFrame->Atoms[iatom].GetFragmentNumber();
				frag_name = MainData->GetFragmentName(curr_frag - 1);
				if (curr_frag != last_frag) {
					//start of a new fragment, punch FRAGNAME
					last_frag = curr_frag;
					File->WriteLine("FRAGNAME=", false);
					File->WriteLine(frag_name, true);
					atomsWritten=0;
					HydrogenIndex=2;
				}
				EFrag *frag = NULL;
				if (strcmp(frag_name, "H2ORHF") != 0 &&
					strcmp(frag_name, "H2ODHT") != 0) {
					std::map<std::string, EFrag>::iterator frag_entry;
					frag_entry = MainData->efrags.find(std::string(frag_name));
					if (frag_entry != MainData->efrags.end()) {
						frag = &(frag_entry->second);
					}
				}
				if (atomsWritten < 3) {	//the EFRAG group only punchs the first three atoms
					//special case the atom labels for now. Eventually I think this should
					//be done via a FRAGNAME database. 
					if (!frag) {
						if (cFrame->Atoms[iatom].GetType() == 8)
							File->WriteLine("O1 ", false);
						else {
							File->WriteLine(mmp::Format("H%ld ", HydrogenIndex), false);
							HydrogenIndex++;
						}
					} else {
						File->WriteLine(frag->GetAtoms()[atomsWritten].GetLabel().c_str(), false);
					}
					File->WriteLine(mmp::Format("%10.5f  %10.5f  %10.5f",
							cFrame->Atoms[iatom].Position.x, cFrame->Atoms[iatom].Position.y,
							cFrame->Atoms[iatom].Position.z), true);
					atomsWritten++;
				}
			}
		}
		File->WriteLine(" $END", true);

		std::map<std::string, EFrag>::const_iterator frag;
		for (frag = MainData->efrags.begin();
			 frag != MainData->efrags.end();
			 ++frag) {
			const std::string& text = frag->second.GetText();
			File->Write(text.c_str(), text.size());
			File->WriteLine("", true);
		}
	}
	if (MainData->InputOptions->FMO.IsFMOActive()) {
		//FMO runs place all the coordinates in the FMOXYZ group
		File->WriteLine(" $FMOXYZ ", true);
		for (int iatom=0; iatom<cFrame->GetNumAtoms(); iatom++) {
			if (!cFrame->Atoms[iatom].IsEffectiveFragment()) {
				const std::string AtomLabel = Prefs->GetAtomLabel(cFrame->Atoms[iatom].GetType()-1);
				File->WriteLine(mmp::Format("%s   %5.1f  %10.5f  %10.5f  %10.5f",
						AtomLabel.c_str(), (float) (cFrame->Atoms[iatom].GetType()), 
						cFrame->Atoms[iatom].Position.x*unitConversion,
						cFrame->Atoms[iatom].Position.y*unitConversion,
						cFrame->Atoms[iatom].Position.z*unitConversion), true);
			}
		}
		File->WriteLine(" $END", true);
	}
}
void DataGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IODataGroupElement));
	if (!Title.empty()) Ele->addChildElement(CML_convert(MMP_IODGTitle), Title.c_str());
	if (PointGroup) {
		snprintf(line, kMaxLineLength, "%d", PointGroup);
		XMLElement * t = Ele->addChildElement(CML_convert(MMP_IODGPointGroup), line);
		if (PGroupOrder) {
			snprintf(line, kMaxLineLength, "%d", PGroupOrder);
			t->addAttribute(CML_convert(MMP_IODGPointGroupOrder), line);
		}
	}
	if (Coord != CoordinateType::invalidCoordinateType)
		Ele->addChildElement(CML_convert(MMP_IODGCoordType), GetCoordTypeText(Coord));
	if (GetNumZVar()) {
		snprintf(line, kMaxLineLength, "%d", GetNumZVar());
		Ele->addChildElement(CML_convert(MMP_IODGNumZVars), line);
	}
	if (GetUnits()) Ele->addChildElement(CML_convert(MMP_IODGUnits), trueXML);
	if (GetUseSym()) Ele->addChildElement(CML_convert(MMP_IODGNoSymFlag), trueXML);
}
void DataGroup::ReadXML(XMLElement * parent) {
	//WriteXML emits the NoSym and Units flags only when they are set, so an
	//absent element means false (InitData starts NoSym at true).
	SetUseSym(false);
	SetUnits(false);
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IODataGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IODGTitle:
					{
						const char * v = child->getValue();
						if (v) SetTitle(v);
					}
						break;
					case MMP_IODGPointGroup:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetPointGroup((GAMESSPointGroup)temp);
							if (child->getAttributeValue(CML_convert(MMP_IODGPointGroupOrder), temp)) 
								SetPointGroupOrder(temp);
						}
					}
						break;
					case MMP_IODGCoordType:
					{
						const char * v = child->getValue();
						if (v) SetCoordType(v);
					}
						break;
					case MMP_IODGNumZVars:
					{
						long temp;
						if (child->getLongValue(temp)) SetNumZVar(temp);
					}
						break;
					case MMP_IODGUnits:
						if (child->getBoolValue(tb))
							SetUnits(tb);
						break;
					case MMP_IODGNoSymFlag:
						if (child->getBoolValue(tb))
							SetUseSym(tb);
						break;
					default:
					{
						LogMessage("Unknown data group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
	//Guess Group functions
//This function is here to provide a default value before returning the string
const char * GuessGroup::GetGuessText(void) const {
	short value = GetGuess();
	if (value == 0) value = 1;

	return ConvertGuessType(value);
}
short GuessGroup::SetGuess(std::string_view GuessText) {
	const std::string text(GuessText); //LocateKeyWord needs the terminator
	short NewGuess = -1;

	for (int i = 1; i < EnumValue(TypeOfGuess::NumberGuessTypes); i++) {
		const char * val = ConvertGuessType(i);
		if (-1 < LocateKeyWord(text.c_str(), val, strlen(val), 7)) {
			NewGuess = i;
			break;
		}
	}
	if (NewGuess<0) return -1;
	NewGuess = SetGuess(NewGuess);
	return NewGuess;
}
const char * GuessGroup::ConvertGuessType(const int & type) {
	switch (static_cast<TypeOfGuess>(type)) {
		case TypeOfGuess::HUCKELGuessType:
			return "HUCKEL";
		case TypeOfGuess::HCOREGuessType:
			return "HCORE";
		case TypeOfGuess::MOREADGuessType:
			return "MOREAD";
		case TypeOfGuess::MOSAVEDGuessType:
			return "MOSAVED";
		case TypeOfGuess::SkipGuessType:
			return "SKIP";	//By hand later?
		default:
			return "invalid";
	}
	return NULL;
}
GuessGroup::GuessGroup(void) {
	InitData();
}
void GuessGroup::InitData(void) {
	MOTolZ = MOTolEquil = 0.0f;
	NumOrbs = 0;
	VecSource = 0;
	GuessType = 0;
	Options = 0;
}
short GuessGroup::EffectiveVecSource(std::size_t numOrbitalSets) const {
	if (VecSource == 1 || numOrbitalSets == 0) return 1;
	if (VecSource >= 2 && static_cast<std::size_t>(VecSource) <= numOrbitalSets + 1)
		return VecSource;
	return 2;
}
/// NORB for GUESS=MOREAD: the group's setting, or when that is zero a guess from
/// the orbital set the vectors come from.
static long MOReadOrbitalCount(const GuessGroup & guess, const Frame & frame) {
	long nOrbs = guess.GetNumOrbs();
	if (nOrbs) return nOrbs;
	const auto & Orbs = frame.GetOrbitalSetVector();
	const short tempVec = guess.EffectiveVecSource(Orbs.size());
	if (tempVec <= 1) return 0;
	const OrbitalRec * OrbSet = Orbs[tempVec - 2].get();
	nOrbs = OrbSet->getNumOccupiedAlphaOrbitals();
	if (nOrbs <= 0) nOrbs = OrbSet->getNumAlphaOrbitals();
	return nOrbs;
}
void GuessGroup::WriteToFile(BufferFile *File, InputData *IData, MoleculeData * MainData) {
	using namespace mmp::deck;
	struct Context {
		const GuessGroup & guess;
		const Frame & frame;
		bool mix; ///< MIX applies to UHF singlets only
	};
	static const Keyword<Context> keywords[] = {
		{"GUESS",
		 [](const Context & c) {
			 return c.guess.GetGuess() ? Text(c.guess.GetGuessText()) : std::nullopt;
		 }},
		{"NORB",
		 [](const Context & c) {
			 const bool moread = c.guess.GetGuess() == EnumValue(TypeOfGuess::MOREADGuessType);
			 return moread ? Int(MOReadOrbitalCount(c.guess, c.frame)) : std::nullopt;
		 }},
		{"PRTMO", [](const Context & c) { return Flag(c.guess.GetPrintMO()); }},
		{"MIX", [](const Context & c) { return Flag(c.mix); }},
	};
	const bool uhf = IData->Control->GetSCFType() == GAMESS_SCFType::GAMESS_UHF;
	const short multiplicity = IData->Control->GetMultiplicity();
	const bool mix = GetMix() && (multiplicity == 1 || multiplicity == 0) && uhf;
	//first determine wether or not the Guess group needs to be punched
	//(mixing alone asks for it only when the multiplicity is set to 1)
	if (!(GetGuess() || GetPrintMO() || (mix && multiplicity))) return;

	File->WriteLine(" $GUESS ", false);
	WriteKeywords(File, keywords, Context{*this, *MainData->GetCurrentFramePtr(), mix});
	File->WriteLine("$END", true);
}
void GuessGroup::WriteVecGroup(BufferFile *File, MoleculeData * lData) {
		//prepare to punch out $Vec information if Guess=MORead
	if (GetGuess() == 3) {
		Frame * lFrame = lData->GetCurrentFramePtr();
		BasisSet * lBasis = lData->GetBasisSet();
		const auto & Orbs = lFrame->GetOrbitalSetVector();
		// Without a basis set the number of basis functions is unknown, so no $VEC
		// group can be written: leave the same reminder as for a missing orbital set.
		const short tempVec = EffectiveVecSource(Orbs.size());
		if (lBasis && tempVec > 1) {
			long NumBasisFuncs = lBasis->GetNumBasisFuncs(false);
			OrbitalRec * OrbSet = Orbs[tempVec - 2].get();
			long nOrbs = GetNumOrbs();
			if (nOrbs <= 0) { //Setup the default value for the orbital count
				nOrbs = OrbSet->getNumOccupiedAlphaOrbitals();
				if (nOrbs <= 0) nOrbs = OrbSet->getNumAlphaOrbitals();
			}
			OrbSet->WriteVecGroup(File, NumBasisFuncs, nOrbs);
		} else {
			File->WriteLine("You must provide a $VEC group here!", true);
		}
	}
}
void GuessGroup::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * Ele = parent->addChildElement(CML_convert(MMP_IOGuessGroupElement));
	if (GuessType) Ele->addChildElement(CML_convert(MMP_IOGGGuessType), ConvertGuessType(GuessType));
	if (NumOrbs) {
		snprintf(line, kMaxLineLength, "%ld", NumOrbs);
		Ele->addChildElement(CML_convert(MMP_IOGGNumOrbs), line);
	}
	if (VecSource) {
		snprintf(line, kMaxLineLength, "%d", VecSource);
		Ele->addChildElement(CML_convert(MMP_IOGGVecSource), line);
	}
	if (GetPrintMO()) Ele->addChildElement(CML_convert(MMP_IOGGPrintMO), trueXML);
	if (GetNOrder()) Ele->addChildElement(CML_convert(MMP_IOGGOrbReorder), trueXML);
	if (GetMix()) Ele->addChildElement(CML_convert(MMP_IOGGOrbMix), trueXML);
	if (MOTolZ) {
		snprintf(line, kMaxLineLength, "%f", MOTolZ);
		Ele->addChildElement(CML_convert(MMP_IOGGMOTolZ), line);
	}
	if (MOTolEquil) {
		snprintf(line, kMaxLineLength, "%f", MOTolEquil);
		Ele->addChildElement(CML_convert(MMP_IOGGMOTolEquil), line);
	}
}
void GuessGroup::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			MMP_IOGuessGroupNS item;
			if (child && CML_convert(child->getName(), item)) {
				bool tb;
				switch (item) {
					case MMP_IOGGGuessType:
					{
						const char * v = child->getValue();
						if (v) SetGuess(v);
					}
						break;
					case MMP_IOGGNumOrbs:
					{
						long temp;
						if (child->getLongValue(temp)) {
							SetNumOrbs(temp);
						}
					}
						break;
					case MMP_IOGGVecSource:
					{
						long temp;
						if (child->getLongValue(temp)) {
							VecSource = temp;
						}
					}
						break;
					case MMP_IOGGPrintMO:
						if (child->getBoolValue(tb))
							SetPrintMO(tb);
						break;
					case MMP_IOGGOrbReorder:
						if (child->getBoolValue(tb))
							SetNOrder(tb);
						break;
					case MMP_IOGGOrbMix:
						if (child->getBoolValue(tb))
							SetMix(tb);
						break;
					case MMP_IOGGMOTolZ:
					{
						double temp;
						if (child->getDoubleValue(temp)) MOTolZ = temp;
					}
						break;
					case MMP_IOGGMOTolEquil:
					{
						double temp;
						if (child->getDoubleValue(temp)) MOTolEquil = temp;
					}
						break;
					default:
					{
						LogMessage("Unknown guess group CML element: %s", child->getName());
					}
				}
			}
		}
	}
}
