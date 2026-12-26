/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Protein Data Bank file reader.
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
#include "Log.h"
#include "DamagedFile.h"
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


/**
 * Parses the Protein Databank Format (just atoms). 
 * @param Buffer A BufferFileObject which the PDB file is buffered into
 * @return Returns 1 upon open success or 0 on error or failure to open
 */
long FileReader::OpenPDBFile(BufferFile * Buffer) {
	char Line[kMaxLineLength];
	long nAtoms;

	ProgressInd->ChangeText("Reading PDB file...");
	Frame * lFrame = MainData->cFrame;
		//First scan the file to determine the atoms
	nAtoms = 0;
	while (Buffer->GetFilePos() < Buffer->GetFileLength()) {
		Buffer->GetLine(Line);
		if (0==FindKeyWord(Line, "ATOM", 4)) ++nAtoms;
		if (0==FindKeyWord(Line, "HETATM", 4)) ++nAtoms;
	}
	Buffer->SetFilePos(0);
	if (nAtoms>0) {
			//allocate memory for the atoms
		if (!MainData->SetupFrameMemory(nAtoms, 0)) throw MemoryError();

		CPoint3D Pos;
		long LinePos;
		int AtomType;
		nAtoms = 0;
			//Scan for Atom or hetAtm lines
			//Format is: a6,i5,2x,a4,a3,2x,i4,4x,3F8.3,2f6.2
			//1 -  6        Record name   "ATOM  "
			//7 - 11        Integer       serial       Atom  serial number.
			//13 - 16        Atom          name         Atom name.
			//17             Character     altLoc       Alternate location indicator.
			//18 - 20        Residue name  resName      Residue name.
			//22             Character     chainID      Chain identifier.
			//23 - 26        Integer       resSeq       Residue sequence number.
			//27             AChar         iCode        Code for insertion of residues.
			//31 - 38        Real(8.3)     x            Orthogonal coordinates for X in Angstroms.
			//39 - 46        Real(8.3)     y            Orthogonal coordinates for Y in Angstroms.
			//47 - 54        Real(8.3)     z            Orthogonal coordinates for Z in Angstroms.
			//55 - 60        Real(6.2)     occupancy    Occupancy.
			//61 - 66        Real(6.2)     tempFactor   Temperature  factor.
			//77 - 78        LString(2)    element      Element symbol, right-justified.
			//79 - 80        LString(2)    charge       Charge  on the atom.
			//This routine only parses simple pdb files. It probably gets many files atom types wrong
			//and it always reads in all atoms including duplicates
		while (Buffer->GetFilePos() < Buffer->GetFileLength()) {
			Buffer->GetLine(Line);
			size_t LineLength = strlen(Line);
				//Only read in the first model in a file
			if (0==FindKeyWord(Line, "ENDMDL", 6)) {
				bool modelFound=false;
				while (Buffer->GetFilePos() < Buffer->GetFileLength()) {
					Buffer->GetLine(Line);
					if (0==FindKeyWord(Line, "MODEL", 5)) {
						modelFound = true;
						break;
					}
				}
				if (!modelFound) break;
				if (Prefs->GetAutoBond())	//setup bonds, if needed
					lFrame->SetBonds(Prefs, false, ProgressInd);
				lFrame = MainData->AddFrame(lFrame->GetNumAtoms(), lFrame->GetNumBonds());
			}
			long atomTest = FindKeyWord(Line, "ATOM", 4);
			long HetTest = FindKeyWord(Line, "HETATM", 4);
			if ((0==atomTest)||(0==HetTest)) {
				AtomType = -1;
				if ((LineLength <= 30) ||
					(sscanf(&(Line[30]), "%8e%8e%8e", &(Pos.x), &(Pos.y), &(Pos.z)) != 3))
					mmp::RefuseLine(*Buffer, Line,
									"expected the atom's x, y and z in columns 31 to 54");
				if (LineLength >= 78) {	//Use the element symbol if present
					unsigned char label[4];
					bool test=false;
					if (isalpha(Line[76])) {
						label[0] = Line[76];
						label[1] = Line[77];
						label[2] = '\0';
						test = true;
					} else if (isalpha(Line[77])) {
						label[0] = Line[77];
						label[1] = '\0';
						test = true;
					}
					if (test)
						AtomType = SetAtomType(label);
				}
				if (AtomType <= 0)	{//If no symbol attempt to use the "name"
					LinePos = 13;
					if (atomTest==0) Line[14] = ' ';
					else if (Line[12] != ' ') LinePos = 12;
					AtomType = SetAtomType((unsigned char *) &(Line[LinePos]));
				}
				if (AtomType > 0) {
					lFrame->AddAtom(AtomType, Pos);
					MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.x));
					MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.y));
					MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.z));
					++nAtoms;
				} else //a pseudo atom of the force field, for example: not damage
					MMP_LOG_WARNING("The PDB atom \"%.4s\" is of no known element and is left out.",
									&(Line[12]));
			}
		}
		if (Prefs->GetAutoBond())	//setup bonds, if needed
			lFrame->SetBonds(Prefs, false, ProgressInd);
	} else
		throw DataError("the file has no ATOM or HETATM line");
	return 1;
}

