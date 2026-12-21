/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Parsers for pieces of a GAMESS log file: ECP, Tinker, SIMOMM, fragment coordinates.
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
#include "myFiles.h"
#include "FileReader.h"
#include <iostream>

//#include "mat2quat.h"
#include "InputData.h"
#include "Prefs.h"
#include <string.h>
#include <string>
#include <stdio.h>
#include <cctype>
#include <fstream>
#include <iostream>
//using namespace std;
#include <new>
#include <algorithm>

#if defined(WIN32)
#undef AddAtom
#endif


long MoleculeData::ParseECPotentials(BufferFile * Buffer) {
	long	ElectronsRemoved = 0, ProtonsRemoved=0, LinePos, atom;
	char	LineText[kMaxLineLength];
	if (cFrame->GetNumAtoms() <= 0) {
		Buffer->SkipnLines(1);
		return 0;
	}
	long *	zcore = new long[cFrame->GetNumAtoms()];
	if (!zcore) throw MemoryError();
	for (atom=0; atom<cFrame->GetNumAtoms(); ++atom) zcore[atom]=0;
	
	FileOffset StartPos = Buffer->GetFilePos();
	//This works for both ECPs and MCPs
	if (!Buffer->LocateKeyWord("CP RUN REMOVES", 14, -1)) {
		delete [] zcore;
		return 0;
	}
	FileOffset EndPos = Buffer->GetFilePos();
	Buffer->GetLine(LineText);	//read in the number of electrons removed
	sscanf(&(LineText[15]),"%ld", &ElectronsRemoved);

		//Now read in the number of protons removed from each atom
	Buffer->SetFilePos(StartPos);
	if (Buffer->LocateKeyWord("MODEL-POTENTIALS", 16, EndPos)) {
		while (Buffer->LocateKeyWord("THE MCP PLACED ON ATOM", 22, EndPos)) {
			Buffer->GetLine(LineText);
			LinePos = FindKeyWord(LineText, "ON ATOM", 7)+7;
			sscanf(&(LineText[LinePos]), "%ld", &atom);
			atom--;
			if (atom>=0 && atom<cFrame->GetNumAtoms()) {
				LinePos = FindKeyWord(LineText, "REMOVES ZCORE=", 14)+14;
				if (LinePos>=14) {
					sscanf(&(LineText[LinePos]), "%ld", &(zcore[atom]));
					if (zcore[atom]>0 && zcore[atom] <= cFrame->Atoms[atom].GetNuclearCharge()) {
						Basis->NuclearCharge[atom] -= zcore[atom];
						ProtonsRemoved += zcore[atom];
					}
				}
			}
		}
	} else {
		while (Buffer->LocateKeyWord("PARAMETERS FOR", 14, EndPos)) {
			Buffer->GetLine(LineText);
			LinePos = FindKeyWord(LineText, "ON ATOM", 7)+7;
			sscanf(&(LineText[LinePos]), "%ld", &atom);
			atom--;
			if (atom>=0 && atom<cFrame->GetNumAtoms()) {
				LinePos = FindKeyWord(LineText, "WITH ZCORE", 10)+10;
				if (LinePos>=10) {
					sscanf(&(LineText[LinePos]), "%ld", &(zcore[atom]));
					if (zcore[atom]>0 && zcore[atom] <= cFrame->Atoms[atom].GetNuclearCharge()) {
						Basis->NuclearCharge[atom] -= zcore[atom];
						ProtonsRemoved += zcore[atom];
					}
				} else {
					LinePos = FindKeyWord(LineText, "ARE THE SAME AS ATOM", 20)+20;
					if (LinePos>=20) {
						long OtherAtom;
						sscanf(&(LineText[LinePos]), "%ld", &OtherAtom);
						OtherAtom --;
						if (OtherAtom>=0 && OtherAtom<atom) {
							zcore[atom] = zcore[OtherAtom];
							Basis->NuclearCharge[atom] -= zcore[atom];
							ProtonsRemoved += zcore[atom];
						}
					}
				}
			}
		}
	}
	delete [] zcore;
	if (ProtonsRemoved != ElectronsRemoved) {
		Basis->NuclearChargesAreValid(false);
//		MessageAlert("Parse Error while reading ECP Potential Data. Use with caution!");
	}
	return ElectronsRemoved;
}
long MoleculeData::ParseTinkerCoordinates(BufferFile *Buffer) {
	char		LineText[kMaxLineLength];
	
	Frame * lFrame = cFrame;
	if (!Buffer->LocateKeyWord("CARTESIAN COORDINATES OF ATOMS IN BULK MODEL", 44)) {
		return 0;
	}	
	//Grab the tinker coordinate output
	
	Buffer->SkipnLines(3);
	FileOffset StartPos = Buffer->GetFilePos();
	if (!(Buffer->LocateKeyWord("-----------", 11, -1))) throw DataError();
	Buffer->BackupnLines(0);	//the dashes may be indented; count whole lines up to their line
	FileOffset test = Buffer->GetFilePos() - StartPos;
	Buffer->SetFilePos(StartPos);
	long numlines = Buffer->GetNumLines(test);
	if (numlines > 0) {
		if (!SetupFrameMemory(numlines, 0)) throw std::bad_alloc();
	} else {
		LogMessage("Unable to locate Tinker coordinates in file.");
		throw DataError();
	}
	for (long i=0; i<numlines; ++i) {
		long linenum;
		CPoint3D	position;
		unsigned char	Label[kMaxLineLength];
		
		Buffer->GetLine(LineText);
		int scannum = sscanf(LineText, "%ld %s %f %f %f", &linenum, Label, &(position.x),
							 &(position.y), &(position.z));
		if (scannum != 5) {
			LogMessage("Error encountered while parsing coordinates.");
			throw DataError();
		}
		int atomtype = SetAtomType(Label);
		mpAtom * newAtom = lFrame->AddAtom(atomtype, position);
		if (newAtom) newAtom->IsSIMOMMAtom(true);
	}
	return 1;
}
long FileReader::ParseSIMMOMLogFile(BufferFile *Buffer, long EnergyPos) {
		char		LineText[kMaxLineLength];

	Frame * lFrame = MainData->cFrame;
	if (!Buffer->LocateKeyWord("CARTESIAN COORDINATES OF ATOMS IN BULK MODEL", 44, EnergyPos)) {
		return 0;
	}	
		//Grab the tinker coordinate output from the top of the file
	ProgressInd->ChangeText("Reading Tinker Coordinates");
	if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
		{throw UserCancel();}

	Buffer->SkipnLines(3);
	FileOffset StartPos = Buffer->GetFilePos();
	if (!(Buffer->LocateKeyWord("-----------", 11, -1))) throw DataError();
	Buffer->BackupnLines(0);	//the dashes may be indented; count whole lines up to their line
	FileOffset test = Buffer->GetFilePos() - StartPos;
	Buffer->SetFilePos(StartPos);
	long numlines = Buffer->GetNumLines(test);
	if (numlines > 0) {
		if (!MainData->SetupFrameMemory(numlines, 0)) throw std::bad_alloc();
	} else {
		LogMessage("Unable to locate Tinker coordinates in file.");
		throw DataError();
	}
	for (long i=0; i<numlines; ++i) {
			long linenum;
			CPoint3D	position;
			unsigned char	Label[kMaxLineLength];
			
		Buffer->GetLine(LineText);
		int scannum = sscanf(LineText, "%ld %s %f %f %f", &linenum, Label, &(position.x),
				&(position.y), &(position.z));
		if (scannum != 5) {
			LogMessage("Error encountered while parsing coordinates.");
			throw DataError();
		}
		int atomtype = SetAtomType(Label);
		mpAtom * newAtom = lFrame->AddAtom(atomtype, position);
		if (newAtom) newAtom->IsSIMOMMAtom(true);
	}
		//Now add the full ab initio atoms
	if (Buffer->LocateKeyWord("COORDINATES (BOHR)", 16, -1)) {	//first normal (ab initio) atoms
		ProgressInd->ChangeText("Reading Coordinates");
		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
			{ AbortOpen("File open canceled by user"); return 0;}

		Buffer->SkipnLines(2);
		StartPos = Buffer->GetFilePos();
		test = Buffer->FindBlankLine() - StartPos;
		numlines = Buffer->GetNumLines(test);
		if (numlines > 0) {
			if (!MainData->SetupFrameMemory(numlines+lFrame->GetNumAtoms(), 0)) throw MemoryError();
		} else {
			LogMessage("Unable to locate coordinates in the file.");
			throw DataError();
		}
		if (!ParseGLogLine(Buffer, lFrame, numlines, 0, &(MainData->MaxSize))) {
			LogMessage("Unable to interpret coordinates.");
			throw DataError();
		}
		lFrame->toggleAbInitioVisibility();
	}
	if (Prefs->GetAutoBond())
		lFrame->SetBonds(Prefs, false, ProgressInd);
	//attempt to read in the atomic basis set
	if (Buffer->LocateKeyWord("ATOMIC BASIS SET", 16)) {
		ProgressInd->ChangeText("Reading atomic basis set");
		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
		{ throw UserCancel();}
		try {
			MainData->ParseGAMESSBasisSet(Buffer);
			BasisSet * Basis = MainData->Basis;
			if (Basis) {	//generate the nuclear charge array
				if (Basis->NuclearCharge[0] == -1) {
					if (MainData->cFrame->GetNumAtoms() == Basis->MapLength) {
						//for the purpose of the basis set, set the charge of mm atoms to 0
						for (long iatom=0; iatom<MainData->cFrame->GetNumAtoms(); ++iatom) {
							if (! MainData->cFrame->Atoms[iatom].IsSIMOMMAtom() )
								Basis->NuclearCharge[iatom] = MainData->cFrame->Atoms[iatom].GetNuclearCharge();
							else
								Basis->NuclearCharge[iatom] = 0;
						}
					}
				}
			}
		}
		catch (MemoryError) {
			if (MainData->Basis) delete MainData->Basis;
			MainData->Basis = NULL;
			MessageAlert("Insufficient Memory to read the Basis Set.");
		}
		catch (const std::bad_alloc &) {
			if (MainData->Basis) delete MainData->Basis;
			MainData->Basis = NULL;
			MessageAlert("Insufficient Memory to read the Basis Set.");
		}
		catch (DataError) {
			MessageAlert("An error occured while reading the basis set, basis set skipped.");
			if (MainData->Basis) delete MainData->Basis;
			MainData->Basis = NULL;
		}
	}

	if (Buffer->LocateKeyWord("QM+MM ENERGY (HARTREE):", 23)) {
		Buffer->GetLine(LineText);
			double FrameEnergy;
		sscanf(&(LineText[23]), "%lf", &FrameEnergy);
		lFrame->Energy = FrameEnergy;
	}

		//Read in normal modes, if present
	MainData->cFrame->ParseNormalModes(Buffer, ProgressInd, Prefs);

	return 1;
}
//routine to parse initial fragment coordinates which are in a real ugly
//format with all of the multipole expantion points
long MoleculeData::ReadInitialFragmentCoords(BufferFile * Buffer) {
	long NumFragmentAtoms = 0, iatom, NumMultipoles=0, FragmentNumber=0;
	char Label[kMaxLineLength], Line[kMaxLineLength];
	Frame * lFrame = GetCurrentFramePtr();
	iatom = lFrame->GetNumAtoms();
	
	//First read in the fragment names which are separate from the coordinates
	//I am not sure why I originally pulled it as "FOR", but GAMESS hasn't used it for some time.
	//	"COORDINATES FOR FRAGMENT"
	while (Buffer->LocateKeyWord("COORDINATES OF FRAGMENT", 23, Buffer->GetFilePos()+200)) {
		if (Buffer->LocateKeyWord("NAMED", 5, Buffer->GetFilePos()+80)) {
			Buffer->GetLine(Line);
			sscanf(&(Line[5]), "%s", Label);
			FragmentNames.push_back(std::string(Label));
		} else Buffer->SkipnLines(1);
	}
	while (Buffer->LocateKeyWord("READING POTENTIAL PARAMETERS FOR FRAGMENT", 40, Buffer->GetFilePos()+200)) {
		Buffer->SkipnLines(1);
	}

	if (Buffer->LocateKeyWord("TOTAL NUMBER OF MULTIPOLE POINTS", 32, Buffer->GetFilePos()+10000)) {
		Buffer->GetLine(Line);
		sscanf(&(Line[32]), " =%ld", &NumMultipoles);
	}
		//Mike finally fixed the spelling of coordinates
	if ((NumMultipoles>0) && (Buffer->LocateKeyWord("MULTIPOLE COORDINATES", 20, Buffer->GetFilePos()+10000) ||
			Buffer->LocateKeyWord("MULTIPOLE CORDINATES", 19, Buffer->GetFilePos()+10000))) {
		Buffer->SkipnLines(3);
		SetupFrameMemory(lFrame->GetNumAtoms() + 10, 0);
		bool workingFragment=false;
		for (int i=0; i<NumMultipoles; ++i) {
				CPoint3D	Pos;
				float		eCharge, nCharge;
			Buffer->GetLine(Line);
			int iscan = sscanf(Line, "%s%f%f%f%f%f", Label, &Pos.x, &Pos.y, &Pos.z,
				&eCharge, &nCharge);
			if (iscan == 6) {
			
					//The fragment output at the top of the log file is very bad for reading 
					//and parsing. First we test on charge (some types have atom positions with
					//zero nuclear but positive electronic charge). Then strip off the 'Z' which
					//may or may not be present, then try to avoid non-atom positions which most of
					//the time have negative charge and often seem to start with 'B'.
				if (eCharge>0.5 || nCharge > 0.5) {
					int AtomType = -1;
					if (std::toupper(Label[0]) == 'B') {
						//a 'B' almost always not an atom
						if (workingFragment) workingFragment=false;	//flag to indicate end of fragment
						if ((std::isalpha(Label[1]))) {
							if (eCharge<3.5 || nCharge < 3.5) continue;
						}
					}
					if ((Label[0] == 'Z') || (Label[0] == 'z')) {	//z represents an atom pos
						Label[0] = Label[1];
						if (std::isalpha(Label[2])) {
							Label[1] = Label[2];
							Label[2] = 0;
						} else Label[1] = 0;
					}
					AtomType = SetAtomType((unsigned char *) &(Label[0]));
					if ((std::toupper(Label[0]) == 'A')&&(AtomType < 0)) {
						AtomType = nCharge;
					}
					if (lFrame->GetNumAtoms() + 1 > static_cast<long>(lFrame->Atoms.capacity()))
						SetupFrameMemory(lFrame->GetNumAtoms() + 10, 0);
					if (AtomType > 0) {
						if (!workingFragment) {
							++FragmentNumber;
							workingFragment = true;
						}
						Pos.x *= kBohr2AngConversion;
						Pos.y *= kBohr2AngConversion;
						Pos.z *= kBohr2AngConversion;
						mpAtom * newAtom = lFrame->AddAtom(AtomType, Pos);
						if (newAtom) newAtom->SetFragmentNumber(FragmentNumber);
						MaxSize = std::max(MaxSize, fabs(Pos.x));
						MaxSize = std::max(MaxSize, fabs(Pos.y));
						MaxSize = std::max(MaxSize, fabs(Pos.z));
						++NumFragmentAtoms;
					}
				} else workingFragment = false;
			}
		}
	}
	return NumFragmentAtoms;
}
void MoleculeData::ReadFragmentCoordinates(BufferFile * Buffer, long NumFragmentAtoms) {
	long		iatom=0, FragmentNumber=0;
	CPoint3D	Pos;
	char		Label[kMaxLineLength], Line[kMaxLineLength];
	Frame *		lFrame = GetCurrentFramePtr();
	Frame *		startFrame = Frames;
	long		referenceFragAtom=0;

	while (iatom<NumFragmentAtoms) {
		Buffer->GetLine(Line);
		if (-1<LocateKeyWord(Line, "FRAGNAME=",9, strlen(Line))) {++FragmentNumber; continue;}
		int iscan = sscanf(Line, "%s%f%f%f", Label, &Pos.x, &Pos.y, &Pos.z);
		if (iscan == 4) {
			int AtomType = -1;
			if ((Label[0] == 'Z') || (Label[0] == 'z')) {	//z represents an atom pos
				Label[0] = Label[1];
				if (std::isalpha(Label[2])) {
					Label[1] = Label[2];
					Label[2] = 0;
				} else Label[1] = 0;
			}
			AtomType = SetAtomType((unsigned char *) &(Label[0]));
			//In the late-2007 style we get only the useless label (starting with an 'A')
			//and the x, y, and z coords. So in order to determine the atomtype we have
			//to reference the initial frame.
			if ((std::toupper(Label[0]) == 'A')&&(AtomType < 0)) {
				while ((referenceFragAtom < startFrame->GetNumAtoms())&&
					   !startFrame->Atoms[referenceFragAtom].IsEffectiveFragment())
					++referenceFragAtom;
				if (referenceFragAtom < startFrame->GetNumAtoms()) {
					AtomType = startFrame->Atoms[referenceFragAtom].Type;
					++referenceFragAtom;
				}
			}
			if (AtomType > 0) {
				mpAtom * newAtom = lFrame->AddAtom(AtomType, Pos);
				if (newAtom) newAtom->SetFragmentNumber(FragmentNumber);
				MaxSize = std::max(MaxSize, fabs(Pos.x));
				MaxSize = std::max(MaxSize, fabs(Pos.y));
				MaxSize = std::max(MaxSize, fabs(Pos.z));
				++iatom;
			}
		}
	}
}
