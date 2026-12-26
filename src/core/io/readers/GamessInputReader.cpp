/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* GAMESS input (.inp) reader and the fragment definition lookup.
	Moved out of Files.cpp without changes to the code. */

#include "Files.h"
#include "Globals.h"
#include "GlobalExceptions.h"
#include "Progress.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Gradient.h"
#include "Internals.h"
#include "BasisSet.h"
#include "SurfaceTypes.h"
#include "BFiles.h"
#include "DamagedFile.h"
#include "myFiles.h"
#include "FileReader.h"

//#include "mat2quat.h"
#include "InputData.h"
#include "Prefs.h"
#include <string.h>
#include <string>
#include <stdio.h>
#include <cctype>
#include <fstream>
//using namespace std;
#include <new>

#if defined(WIN32)
#undef AddAtom
#endif

namespace {

/// Whether the lines after an atom of $DATA, up to end, start its basis set, which a blank
/// line ends: a shell or basis name and a whole number, or a name alone. An atom has a
/// nuclear charge there, and more numbers. The position in file does not change.
bool StartsInlineBasis(BufferFile & file, FileOffset end) {
	const FileOffset start = file.GetFilePos();
	if (start >= end) return false;
	char line[kMaxLineLength + 1], name[kMaxLineLength + 1], number[kMaxLineLength + 1];
	float x, y, z;
	file.GetLine(line);
	file.SetFilePos(start);
	const int items = sscanf(line, "%s %s %f %f %f", name, number, &x, &y, &z);
	return (items == 1) || ((items > 1) && (items < 5) && (strchr(number, '.') == NULL));
}

} // namespace

/**
  * Adds support for opening GAMESS Input (.INP) files. 
  * @param Buffer A BufferFileObject that the .INP or .inp file is buffered
  * into to make parsing the file easier.  See the BufferFile object for 
  * valid BufferFile operations.
*/
std::map<std::string, EFrag>::const_iterator FileReader::FindFragmentDef(std::string fragName) {
	std::map<std::string, EFrag>::const_iterator result;
	//first search in the existing list of fragments
	result = MainData->efrags.find(fragName);
	if (result == MainData->efrags.end()) {
		//It's not in the existing list. Search in the fragment library
		std::string libraryName;
		std::string definition;
		if (fragmentLookup && fragmentLookup(fragName, libraryName, definition)) {
			//found it. Add it to the current list of fragment definitions
			MainData->efrags.insert(std::pair<std::string, EFrag>(libraryName, EFrag(definition)));
			result = MainData->efrags.find(fragName);
		}
	}
	return result;
}

long FileReader::OpenGAMESSInput(BufferFile * Buffer) {
	char	Line[kMaxLineLength], token[kMaxLineLength], DFTTYP[kMaxLineLength]="";
	int	scanerr;
	long	nAtoms;
	FileOffset StartPos, EndPos;
	bool	BoolTest, EndOfGroup;

	ProgressInd->ChangeText("Reading GAMESS input file...");

	MainData->InputOptions.reset(new InputData);

	EndOfGroup = false;
	if (Buffer->FindGroup("CONTRL")) {
		do {
			Buffer->GetLine(Line);
			if (ReadStringKeyword(Line, "SCFTYP", token))
				MainData->InputOptions->Control->SetSCFType(token);
			if (ReadStringKeyword(Line, "RUNTYP", token))
				MainData->InputOptions->Control->SetRunType(token);
			if (ReadLongKeyword(Line, "MPLEVL", &nAtoms))
				MainData->InputOptions->Control->SetMPLevel(nAtoms);
			if (ReadStringKeyword(Line, "CITYP", token))
				MainData->InputOptions->Control->SetCIType(token);
			if (ReadStringKeyword(Line, "COORD", token))
				MainData->InputOptions->Data->SetCoordType(token);
			if (ReadStringKeyword(Line, "UNITS", token))
				MainData->InputOptions->Data->SetUnitsFromText(token);
			if (ReadLongKeyword(Line, "ICHARG", &nAtoms))
				MainData->InputOptions->Control->SetCharge(nAtoms);
			if (ReadStringKeyword(Line, "LOCAL", token))
				MainData->InputOptions->Control->SetLocal(token);
			if (ReadLongKeyword(Line, "MULT", &nAtoms))
				MainData->InputOptions->Control->SetMultiplicity(nAtoms);
			if (ReadLongKeyword(Line, "MAXIT", &nAtoms))
				MainData->InputOptions->Control->SetMaxIt(nAtoms);
			if (ReadStringKeyword(Line, "ECP", token))
				MainData->InputOptions->Basis->SetECPPotential(token);
			if (ReadStringKeyword(Line, "PP", token))
				MainData->InputOptions->Basis->SetECPPotential(token);
			//look for the DFTTYP keyword, but we must allow for reading the DFT group
			//later before setting the functional since it depends on the method
			ReadStringKeyword(Line, "DFTTYP", DFTTYP);
			if (ReadLongKeyword(Line, "ISPHER", &nAtoms)) {
				if (nAtoms == 1)
					MainData->InputOptions->Control->UseSphericalHarmonics(true);
			}
			if (ReadLongKeyword(Line, "NOSYM", &nAtoms)) {
				MainData->InputOptions->Data->SetUseSym((nAtoms==0));
			}
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
					//scan for multiple occurances of this group
				if (!Buffer->FindGroup("CONTRL")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("BASIS")) {
		do {
			Buffer->GetLine(Line);
			if (ReadStringKeyword(Line, "GBASIS", token))
				MainData->InputOptions->Basis->SetBasis(token);
			if (ReadLongKeyword(Line, "NGAUSS", &nAtoms))
				MainData->InputOptions->Basis->SetNumGauss(nAtoms);
			if (ReadLongKeyword(Line, "NDFUNC", &nAtoms))
				MainData->InputOptions->Basis->SetNumDFuncs(nAtoms);
			if (ReadLongKeyword(Line, "NPFUNC", &nAtoms))
				MainData->InputOptions->Basis->SetNumPFuncs(nAtoms);
			if (ReadLongKeyword(Line, "NFFUNC", &nAtoms))
				MainData->InputOptions->Basis->SetNumFFuncs(nAtoms);
			if (ReadBooleanKeyword(Line, "DIFFS", &BoolTest))
				MainData->InputOptions->Basis->SetDiffuseS(BoolTest);
			if (ReadBooleanKeyword(Line, "DIFFSP", &BoolTest))
				MainData->InputOptions->Basis->SetDiffuseSP(BoolTest);
			if (ReadStringKeyword(Line, "POLAR", token))
				MainData->InputOptions->Basis->SetPolar(token);

			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
					//scan for multiple occurances of this group
				if (!Buffer->FindGroup("BASIS")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("SYSTEM")) {
		do {
			Buffer->GetLine(Line);
			if (ReadLongKeyword(Line, "TIMLIM", &nAtoms))
				MainData->InputOptions->System->SetTimeLimit(nAtoms);
			if (ReadLongKeyword(Line, "MEMORY", &nAtoms))
				MainData->InputOptions->System->SetMemory(nAtoms);
			if (ReadLongKeyword(Line, "MEMDDI", &nAtoms))
				MainData->InputOptions->System->SetMemDDI(nAtoms);
			if (ReadBooleanKeyword(Line, "PARALL", &BoolTest))
				MainData->InputOptions->System->SetParallel(BoolTest);
			if (ReadLongKeyword(Line, "KDIAG", &nAtoms))
				MainData->InputOptions->System->SetDiag(nAtoms);
			if (ReadBooleanKeyword(Line, "COREFL", &BoolTest))
				MainData->InputOptions->System->SetCoreFlag(BoolTest);
			if (ReadStringKeyword(Line, "BALTYP", token)) {
				nAtoms = FindKeyWord(token, "NXTVAL", 6);
				if (nAtoms > -1)
					MainData->InputOptions->System->SetBalanceType(true);
			}
			if (ReadBooleanKeyword(Line, "XDR", &BoolTest))
				MainData->InputOptions->System->SetXDR(BoolTest);

			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
					//scan for multiple occurances of this group
				if (!Buffer->FindGroup("SYSTEM")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("GUESS")) {
		if (!MainData->InputOptions->Guess) MainData->InputOptions->Guess.reset(new GuessGroup);
		do {
			Buffer->GetLine(Line);
			if (ReadStringKeyword(Line, "GUESS", token))
				MainData->InputOptions->Guess->SetGuess(token);
			if (ReadLongKeyword(Line, "NORB", &nAtoms))
				MainData->InputOptions->Guess->SetNumOrbs(nAtoms);
			if (ReadBooleanKeyword(Line, "PRTMO", &BoolTest))
				MainData->InputOptions->Guess->SetPrintMO(BoolTest);
			if (ReadBooleanKeyword(Line, "MIX", &BoolTest))
				MainData->InputOptions->Guess->SetMix(BoolTest);
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
														//scan for multiple occurances of this group
				if (!Buffer->FindGroup("GUESS")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("SCF")) {
		if (!MainData->InputOptions->SCF) MainData->InputOptions->SCF.reset(new SCFGroup);
		do {
			Buffer->GetLine(Line);
			if (ReadBooleanKeyword(Line, "DIRSCF", &BoolTest))
				MainData->InputOptions->SCF->SetDirectSCF(BoolTest);
			if (ReadBooleanKeyword(Line, "FDIFF", &BoolTest))
				MainData->InputOptions->SCF->SetFockDiff(BoolTest);
			if (ReadLongKeyword(Line, "NCONV", &nAtoms))
				MainData->InputOptions->SCF->SetConvergance(nAtoms);
			if (ReadBooleanKeyword(Line, "UHFNOS", &BoolTest))
				MainData->InputOptions->SCF->SetUHFNO(BoolTest);
			if (ReadLongKeyword(Line, "NCO", &nAtoms))
				MainData->InputOptions->SCF->SetGVBNumCoreOrbs(nAtoms);
			if (ReadLongKeyword(Line, "NPAIR", &nAtoms))
				MainData->InputOptions->SCF->SetGVBNumPairs(nAtoms);
			if (ReadLongKeyword(Line, "NSETO", &nAtoms))
				MainData->InputOptions->SCF->SetGVBNumOpenShells(nAtoms);
			if (ReadStringKeyword(Line, "NO(1)", token)) {
				int nchar = 0;
				size_t tlen = strlen(token);
				MainData->InputOptions->SCF->ClearGVBOpenShellDeg();
				while (nchar < static_cast<int>(tlen)) {
					int nchar2=0;
					long shellDeg;
					if (sscanf(&(token[nchar]), "%ld%n", &shellDeg, &nchar2) == 1) {
						nchar += nchar2+1;
						MainData->InputOptions->SCF->AddGVBOpenShellDeg(shellDeg);
					} else
						break;
				}
			}
			if (ReadStringKeyword(Line, "NPREO(1)", token)) { //npreo should have 2 or 4 integer elements
				int nchar = 0;
				size_t tlen = strlen(token);
				int npreoValues=0;
				MainData->InputOptions->SCF->ClearNPREOArray();
				while (nchar < static_cast<int>(tlen)) {
					int nchar2=0;
					long npreoVal;
					if (sscanf(&(token[nchar]), "%ld%n", &npreoVal, &nchar2) == 1) {
						nchar += nchar2+1;
						MainData->InputOptions->SCF->AddNPREOValue(npreoVal);
						npreoValues++;
					} else
						break;
				}
				if ((npreoValues!=2)&&(npreoValues!=4)) {
					LogMessage("Unexpected number of NPREO values encountered!");
				}
			}
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
														//scan for multiple occurances of this group
				if (!Buffer->FindGroup("SCF")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("MP2")) {
		if (!MainData->InputOptions->MP2) MainData->InputOptions->MP2.reset(new MP2Group);
		do {
			float tempf;
			Buffer->GetLine(Line);
			if (ReadLongKeyword(Line, "NACORE", &nAtoms))
				MainData->InputOptions->MP2->SetNumCoreElectrons(nAtoms);
			if (ReadBooleanKeyword(Line, "MP2PRP", &BoolTest))
				MainData->InputOptions->MP2->SetMP2Prop(BoolTest);
			if (ReadBooleanKeyword(Line, "LMOMP2", &BoolTest))
				MainData->InputOptions->MP2->SetLMOMP2(BoolTest);
			if (ReadLongKeyword(Line, "NWORD", &nAtoms))
				MainData->InputOptions->MP2->SetMemory(nAtoms);
			if (ReadLongKeyword(Line, "METHOD", &nAtoms))
				MainData->InputOptions->MP2->SetMethod(nAtoms);
			if (ReadStringKeyword(Line, "AOINTS", token))
				MainData->InputOptions->MP2->SetAOIntMethod(token);
			if (ReadFloatKeyword(Line, "CUTOFF", &tempf))
				MainData->InputOptions->MP2->SetIntCutoff(tempf);
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
														//scan for multiple occurances of this group
				if (!Buffer->FindGroup("MP2")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("FORCE")) {
		if (!MainData->InputOptions->Hessian) MainData->InputOptions->Hessian.reset(new HessianGroup);
		do {
			float tempf;
			Buffer->GetLine(Line);
			if (ReadStringKeyword(Line, "METHOD", token))
				MainData->InputOptions->Hessian->SetAnalyticMethod(
						strncasecmp(token, "ANALYTIC", 8) == 0);
			if (ReadLongKeyword(Line, "NVIB", &nAtoms))
				MainData->InputOptions->Hessian->SetDoubleDiff(nAtoms==2);
			if (ReadFloatKeyword(Line, "VIBSIZ", &tempf))
				MainData->InputOptions->Hessian->SetDisplacementSize(tempf);
			if (ReadBooleanKeyword(Line, "PURIFY", &BoolTest))
				MainData->InputOptions->Hessian->SetPurify(BoolTest);
			if (ReadBooleanKeyword(Line, "PRTIFC", &BoolTest))
				MainData->InputOptions->Hessian->SetPrintFC(BoolTest);
			if (ReadBooleanKeyword(Line, "VIBANL", &BoolTest))
				MainData->InputOptions->Hessian->SetVibAnalysis(BoolTest);
			if (ReadFloatKeyword(Line, "SCLFAC", &tempf))
				MainData->InputOptions->Hessian->SetFreqScale(tempf);
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
														//scan for multiple occurances of this group
				if (!Buffer->FindGroup("FORCE")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("STATPT")) {
		if (!MainData->InputOptions->StatPt) MainData->InputOptions->StatPt.reset(new StatPtGroup);
		do {
			float tempf;
			Buffer->GetLine(Line);
			if (ReadFloatKeyword(Line, "OPTTOL", &tempf))
				MainData->InputOptions->StatPt->SetOptConvergance(tempf);
			if (ReadLongKeyword(Line, "NSTEP", &nAtoms))
				MainData->InputOptions->StatPt->SetMaxSteps(nAtoms);
			if (ReadStringKeyword(Line, "METHOD", token))
				MainData->InputOptions->StatPt->SetMethod(token);
			if (ReadFloatKeyword(Line, "DXMAX", &tempf))
				MainData->InputOptions->StatPt->SetInitRadius(tempf);
			if (ReadFloatKeyword(Line, "TRMAX", &tempf))
				MainData->InputOptions->StatPt->SetMaxRadius(tempf);
			if (ReadFloatKeyword(Line, "TRMIN", &tempf))
				MainData->InputOptions->StatPt->SetMinRadius(tempf);
			if (ReadLongKeyword(Line, "IFOLOW", &nAtoms))
				MainData->InputOptions->StatPt->SetModeFollow(nAtoms);
			if (ReadBooleanKeyword(Line, "STPT", &BoolTest))
				MainData->InputOptions->StatPt->SetStatPoint(BoolTest);
			if (ReadFloatKeyword(Line, "STSTEP", &tempf))
				MainData->InputOptions->StatPt->SetStatJump(tempf);
			if (ReadLongKeyword(Line, "IHREP", &nAtoms))
				MainData->InputOptions->StatPt->SetHessRecalcInterval(nAtoms);
			if (ReadLongKeyword(Line, "NPRT", &nAtoms))
				MainData->InputOptions->StatPt->SetAlwaysPrintOrbs(nAtoms==1);
			if (ReadStringKeyword(Line, "HESS", token))
				MainData->InputOptions->StatPt->SetHessMethod(token);
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
														//scan for multiple occurances of this group
				if (!Buffer->FindGroup("STATPT")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("DFT")) {
		do {
			Buffer->GetLine(Line);
			if (ReadStringKeyword(Line, "METHOD", token))
				MainData->InputOptions->DFT.SetMethodGrid(
					   strncasecmp(token, "GRIDFREE", 8) != 0);
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
														//scan for multiple occurances of this group
				if (!Buffer->FindGroup("DFT")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	//Now can save the functional that is read from the contrl group
	if (strlen(DFTTYP) > 0) {
		MainData->InputOptions->DFT.SetFunctional(DFTTYP);
		if (MainData->InputOptions->DFT.GetFunctional() > 0)
			MainData->InputOptions->Control->UseDFT(true);
		else
			LogMessage("Unknown DFTTYP detected, ignored.");
	}
	
	Buffer->SetFilePos(0);	//restart search from beginning of file
	EndOfGroup = false;
	if (Buffer->FindGroup("FMO")) {
		MainData->InputOptions->FMO.FMOActive(true);
		do {
			Buffer->GetLine(Line);
			if (ReadLongKeyword(Line, "NFRAG", &nAtoms))
				MainData->InputOptions->FMO.SetNumberFragments(nAtoms);
			//The rest of the items in this group depend on the # of atoms so parse them after the coordinates
			
			if (-1 < FindKeyWord(Line, "$END", 4)) {	//End of this group
				//scan for multiple occurances of this group
				if (!Buffer->FindGroup("FMO")) EndOfGroup = true;
			}
		} while (!EndOfGroup);
	}
	float unitConversion = 1.0f;
	if (MainData->InputOptions->Data->GetUnits()) unitConversion = kBohr2AngConversion;
	Buffer->SetFilePos(0);	//restart search from beginning of file
	Frame * lFrame = MainData->GetCurrentFramePtr();
	if (Buffer->FindGroup("DATA")) {
		Buffer->SkipnLines(1);
		Buffer->GetLine(Line);	//1st line is a title line
		MainData->InputOptions->Data->SetTitle(Line);
		Buffer->GetLine(Line);	//2nd line contains the point group
		if (FindKeyWord(Line, "$END", 4) < 0) {	// Make sure we're not at $END
			scanerr = sscanf(Line, "%s %ld", token, &nAtoms);
			MainData->InputOptions->Data->SetPointGroup(token);
			if (scanerr == 2)	//if a number was read in set the order
				MainData->InputOptions->Data->SetPointGroupOrder(nAtoms);
				//If !C1 then skip the blank line well I guess rarely it isn't blank...
			if (-1 == FindKeyWord(token, "C1", 2)) Buffer->SkipnLines(1);
			StartPos = Buffer->GetFilePos();
			if (!Buffer->LocateKeyWord("$END", 4)) throw DataError("the $DATA group has no $END");
			EndPos = Buffer->GetFilePos() - 1;
			Buffer->SetFilePos(StartPos);
			nAtoms = Buffer->GetNumLines(EndPos - StartPos);
			if (MainData->InputOptions->FMO.IsFMOActive()) nAtoms=0;	//FMO coordinates are in $FMOXYZ
			if (nAtoms > 0) {
				if (MainData->InputOptions->Data->GetCoordType() <=
					CoordinateType::CartesianCoordType) {
					if (!MainData->SetupFrameMemory(nAtoms, 0)) throw MemoryError();
					while (Buffer->GetFilePos() < EndPos) {
							CPoint3D	pos;
							float		AtomType=-1;
						Buffer->GetLine(Line);
						if (IsBlank(Line)) continue;
						if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
						{ throw UserCancel();}
						pos.x = pos.y = pos.z = 0.0f;
						int linecount = sscanf(Line, "%s %f %f %f %f", token, &AtomType, &pos.x, &pos.y, &pos.z);
						pos *= unitConversion;
						if (linecount != 5)
							mmp::RefuseLine(*Buffer, Line,
											"expected an atom's name, nuclear charge, x, y and z");
						if (AtomType < 1) //a ghost atom, for example
							LogMessage("Warning: Parsing issue with the line: %s", Line);
						lFrame->AddAtom(AtomType, pos);
						if (!StartsInlineBasis(*Buffer, EndPos)) continue;
						StartPos = Buffer->FindBlankLine();
						if ((StartPos <= EndPos)&&(StartPos>-1)) {	//basis set is inlined in $DATA
							Buffer->SetFilePos(StartPos);	//just skip over it
							Buffer->SkipnLines(1);
						}
					}
					if (((MainData->InputOptions->Data->GetCoordType() ==
						  CoordinateType::UniqueCoordType) ||
						 (MainData->InputOptions->Data->GetCoordType() ==
						  CoordinateType::invalidCoordinateType)) &&
						(MainData->InputOptions->Data->GetPointGroup() >
						 GAMESSPointGroup::GAMESS_C1) &&
						(lFrame->GetNumAtoms() > 0)) {
						//Generate symmetry dependant atoms
						for (int i=0; i<lFrame->GetNumAtoms(); ++i)
							lFrame->Atoms[i].IsSymmetryUnique(true);
						MainData->GenerateSymmetryDependentAtoms();
					}
				} else if (MainData->InputOptions->Data->GetCoordType() <=
						   CoordinateType::ZMTCoordType) {
					FileOffset bPos = Buffer->FindBlankLine();
					if ((bPos > 0)&&(bPos < EndPos)) {
						nAtoms = Buffer->GetNumLines(bPos - StartPos);
					}
					if (nAtoms > 0) {
						if (!MainData->SetupFrameMemory(nAtoms, 0)) throw MemoryError();
					} else {
						throw DataError("the $DATA group has no atoms");
					}
					MainData->ParseZMatrix(Buffer, nAtoms, Prefs);
				} else if (MainData->InputOptions->Data->GetCoordType() <=
						   CoordinateType::ZMTMPCCoordType) {
					if (nAtoms > 0) {
						if (!MainData->SetupFrameMemory(nAtoms, 0)) throw MemoryError();
					} else {
						throw DataError("the $DATA group has no atoms");
					}
					MainData->ParseMOPACZMatrix(Buffer, nAtoms, Prefs);
				}
				if (Prefs->GetAutoBond())	//setup bonds, if needed
					lFrame->SetBonds(Prefs, false, ProgressInd);
			}
		}
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	if (MainData->InputOptions->FMO.IsFMOActive() && Buffer->FindGroup("FMOXYZ")) {
		Buffer->SkipnLines(1);
		StartPos = Buffer->GetFilePos();
		if (!Buffer->LocateKeyWord("$END", 4)) throw DataError("the $FMOXYZ group has no $END");
		EndPos = Buffer->GetFilePos() - 1;
		Buffer->SetFilePos(StartPos);
		nAtoms = Buffer->GetNumLines(EndPos - StartPos);
		if (nAtoms > 0) {
			ProgressInd->ChangeText("Reading FMO Coordinates...");
			if (!MainData->SetupFrameMemory(nAtoms, 0)) throw MemoryError();
			while (Buffer->GetFilePos() < EndPos) {
				CPoint3D	pos;
				float		AtomType=-1;
				char		token2[kMaxLineLength];
				Buffer->GetLine(Line);
				if (IsBlank(Line)) continue;
				if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
				{ throw UserCancel();}
				pos.x = pos.y = pos.z = 0.0f;
				//The form is token (skip) atomic charge or symbol, x y z coords
				int linecount = sscanf(Line, "%s %s %f %f %f", token, token2, &pos.x, &pos.y, &pos.z);
				if (isdigit(token2[0])) sscanf(token2, "%f", &AtomType);
				else AtomType = SetAtomType((unsigned char *) token2);
				if ((linecount != 5) || ((AtomType < 1) && !isdigit(token2[0])))
					mmp::RefuseLine(*Buffer, Line, "expected an atom's name, element, x, y and z");
				pos *= unitConversion;
				lFrame->AddAtom(AtomType, pos);
			}
			if (Prefs->GetAutoBond()) {	//setup bonds, if needed
				lFrame->SetBonds(Prefs, false, ProgressInd);
			}
		}
	}
	Buffer->SetFilePos(0);	//restart search from beginning of file
	if (Buffer->FindGroup("EFRAG")) {
		Buffer->SkipnLines(1);
		Buffer->GetLine(Line);	//1st line has all of the options
		if (ReadStringKeyword(Line, "METHOD", token)) {
			MainData->InputOptions->EFP.SetCoordinatesType(token);
		}
		if (ReadStringKeyword(Line, "POLMETHD", token)) {
			MainData->InputOptions->EFP.SetPolMethod(token);
		}
		if (ReadStringKeyword(Line, "POSITION", token)) {
			MainData->InputOptions->EFP.SetPositionType(token);
		}
		long tag;
		if (ReadLongKeyword(Line, "COORD", &tag))
			MainData->InputOptions->EFP.SetMaxMOs(tag);
		if (ReadLongKeyword(Line, "MXBF", &tag))
			MainData->InputOptions->EFP.SetMaxBasisFunctions(tag);
		if (ReadLongKeyword(Line, "NBUFFMO", &tag))
			MainData->InputOptions->EFP.SetNumBufferMOs(tag);

		FileOffset former_pos, found_it;
		//Now tackle the individual fragment definitions
		//These should consist of 4 line blocks of Fragname=xxx followed by three atom lines
		//For now I am only going to deal with cartesian coordinates
		if (MainData->InputOptions->EFP.UseCartesianCoordinates()) {
			mpAtom *atm;
			CPoint3D dst_locs[3];
			CPoint3D pos;
			long fstart;
			long match[3] = {0, 0, 0};
			CPoint3D src_locs[3];
			std::string labels[3];
			long fragNum;
			int i;
			CPoint3D new_pos;
			CPoint3D rot_pos;
			CPoint3D curr_pos;
			CPoint3D orig;
			Matrix4D vec2vec;
			CPoint3D src_vec;
			CPoint3D dst_vec;
			CPoint3D dst_vec2;
			CPoint3D dst_norm;
			CPoint3D mid_norm;
			CPoint3D mid_vec1, mid_vec2;
			float dot;

			Buffer->GetLine(Line);
			while (ReadStringKeyword(Line, "FRAGNAME", token)) {
				if (!strcasecmp(token, "H2ORHF") || !strcasecmp(token, "H2ODFT")) {	//builtin EFP1 style is limited to H2O with known labels
					MainData->FragmentNames.push_back(std::string(token));
					fragNum = MainData->FragmentNames.size();
					int		AtomType;
					for (i=0; i<3; ++i) {
						AtomType = -1;
						Buffer->GetLine(Line);
						//lines have format "label x, y, z"
						if (sscanf(Line, "%s %f %f %f", token, &pos.x, &pos.y, &pos.z) != 4)
							mmp::RefuseLine(*Buffer, Line,
											"expected a fragment atom and its x, y and z");
						pos *= unitConversion;
						if (!strcasecmp(token, "O1")) AtomType = 8;
						else if (!strcasecmp(token, "H2")||!strcasecmp(token, "H3")) AtomType = 1;
						if (AtomType > 0) {
							atm = lFrame->AddAtom(AtomType, pos);
							atm->SetFragmentNumber(fragNum);
						}
					}
				}

				// Custom fragment type.
				else {

					// Read the three atoms that setup the fragment.  These
					// should be in angstroms.
					MainData->FragmentNames.push_back(std::string(token));
					fragNum = MainData->FragmentNames.size();
					char label[kMaxLineLength];
					for (i = 0; i < 3; ++i) {
						Buffer->GetLine(Line);
						if (sscanf(Line, "%s %f %f %f", label, &(dst_locs[i].x), &(dst_locs[i].y),
								   &(dst_locs[i].z)) != 4)
							mmp::RefuseLine(*Buffer, Line,
											"expected a fragment atom and its x, y and z");
						dst_locs[i] *= unitConversion;
						labels[i] = label;
						/* std::cout << "Line: " << Line << std::endl; */
						/* atm = lFrame->AddAtom(1, dst_locs[i]); */
						/* atm->SetFragmentNumber(fragNum); */
					}

					// See if the fragment template has been loaded in already.
					// If so, go ahead and parse it.
					std::map<std::string, EFrag>::iterator frag;
					frag = MainData->efrags.find(token);
					if (frag == MainData->efrags.end()) {
						// save current position
						former_pos = Buffer->GetFilePos();

						// look for fragment definition
						found_it = Buffer->FindGroup(token);
						if (!found_it) {
							throw DataError("the EFP2 fragment " + std::string(token) +
											" is not defined");
						}
						// get definition text
						std::string running_text;
						Buffer->GetLine(Line);
						while (FindKeyWord(Line, "$END", 4) < 0) {
							running_text += Line;
							running_text += "\n";
							Buffer->GetLine(Line);
						}
						running_text += Line;

						// restore file position
						Buffer->SetFilePos(former_pos);

						// get text
						MainData->efrags.insert(std::pair<std::string, EFrag>(token, EFrag(running_text)));
						frag = MainData->efrags.find(token);
					}

					fstart = lFrame->GetNumAtoms();
					const std::vector<EFragAtom>& labeled_atoms = frag->second.GetAtoms();
					std::vector<EFragAtom>::const_iterator efrag_atom;

					for (efrag_atom = labeled_atoms.begin();
						 efrag_atom != labeled_atoms.end();
						 ++efrag_atom) {

						if (efrag_atom->GetLabel().compare(labels[0]) == 0) {
							match[0] = lFrame->GetNumAtoms();
							src_locs[0] = efrag_atom->GetCoords();
						} else if (efrag_atom->GetLabel().compare(labels[1]) == 0) {
							match[1] = lFrame->GetNumAtoms();
							src_locs[1] = efrag_atom->GetCoords();
						} else if (efrag_atom->GetLabel().compare(labels[2]) == 0) {
							match[2] = lFrame->GetNumAtoms();
							src_locs[2] = efrag_atom->GetCoords();
						}

						atm = lFrame->AddAtom(efrag_atom->GetAtomicNumber(),
											  efrag_atom->GetCoords());
						atm->SetFragmentNumber(fragNum);
					}

					// We first find a rotation that one will align a vector
					// in the fragment template to the corresponding vector in
					// the destination space.
					dst_vec = dst_locs[1] - dst_locs[0];
					Normalize3D(&dst_vec);

					src_vec = src_locs[1] - src_locs[0];
					Normalize3D(&src_vec);

					SetRotationMatrix(vec2vec, &src_vec, &dst_vec);

					// The common vector now serves as an axis of rotation.  We
					// need to rotate the fragment template plane so that it
					// coincides with the destination plane.  The angle of rotation
					// can be determined by the angle between the two planes'
					// normals.
					lFrame->GetAtomPosition(match[0], orig);
					Rotate3DOffset(vec2vec, src_locs[1] - orig, &mid_vec1);
					Rotate3DOffset(vec2vec, src_locs[2] - orig, &mid_vec2);
					UnitCrossProduct3D(&mid_vec1, &mid_vec2, &mid_norm);

					dst_vec2 = dst_locs[2] - dst_locs[0];
					UnitCrossProduct3D(&dst_vec, &dst_vec2, &dst_norm);

					Matrix4D tri2tri;
					dot = DotProduct3D(&mid_norm, &dst_norm);

					// Technically, the axis of rotation (the aligned vector)
					// might be facing a different direction than we think it
					// is. To be consistent, we instead use the axis that is
					// normal to both planes' normals. It points in the same
					// or opposite direction as dst_vec.
					CPoint3D axis;
					UnitCrossProduct3D(&mid_norm, &dst_norm, &axis);
					RotateAroundAxis(tri2tri, axis, acos(dot) * 180.0 / kPi);

					// We concatenate the two rotation matrices.
					Matrix4D transform;
					MultiplyMatrix(vec2vec, tri2tri, transform);

					// Okay, for each atom we added for this fragment instance,
					// we move all fragment atoms into destination space. We
					// translate to make the base fragment atom the origin and
					// then rotate to align the fragment with the destination
					// plane, and then translate by the base destination atom.
					for (long ii = fstart; ii < lFrame->GetNumAtoms(); ++ii) {
						lFrame->GetAtomPosition(ii, curr_pos);
						new_pos = curr_pos - orig;
						Rotate3DOffset(transform, new_pos, &rot_pos);
						new_pos = rot_pos + dst_locs[0];
						lFrame->SetAtomPosition(ii, new_pos);
					}
				}

				Buffer->GetLine(Line);
					//At some point GAMESS started printing out all fragment atoms instead of the first three,
					//since the code above has already properly obtained the full fixed fragment geometry just
					//skip the user provided set which could be incorrect.
				while (((0>FindKeyWord(Line, "FRAGNAME", 8))&&(0>FindKeyWord(Line, "$END", 4)))) {
					Buffer->GetLine(Line);
				}
			}
		}

		lFrame->SetBonds(Prefs, true, NULL, false);

	}
	if (MainData->InputOptions->FMO.IsFMOActive()) {
		Buffer->SetFilePos(0);	//restart search from beginning of file
		if (Buffer->FindGroup("FMO")) {
			FileOffset startFMO = Buffer->GetFilePos();
			FileOffset FMOEndOfGroup;
			if (Buffer->LocateKeyWord("$END", 4)) {
				FMOEndOfGroup = Buffer->GetFilePos();
			} else {
				FMOEndOfGroup = -1;
				LogMessage("The FMO group does not have proper termination.");
			}
			Buffer->SetFilePos(startFMO);
			//Parse the items that depend on the # of atoms
			//The rest of the items in this group depend on the # of atoms so parse them after the coordinates
			
			if (Buffer->LocateKeyWord("INDAT", 5, FMOEndOfGroup)) {
				MainData->ParseFMOIds(Buffer, lFrame->GetNumAtoms(), FMOEndOfGroup);
			}
		}
	}
	return 1;
}
