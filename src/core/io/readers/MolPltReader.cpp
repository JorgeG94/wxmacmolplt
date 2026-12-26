/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* MolPlt (.mol) file reader.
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


long FileReader::OpenMolPltFile(BufferFile *Buffer) {
	long				j,ii, nkinds=0, catm, iscanerr=0, LineLength, LinePos=0, fileAtoms=0,
						fileBonds=0;
	int					test=0, nchar;
	long				Mode=0;
	float				BondLength=0.0f;
	char				LineText[kMaxLineLength+1], KeyWord[kMaxLineLength+1], token[5];

	ProgressInd->ChangeText("Reading MolPlt format file...");
	Frame * lFrame = MainData->cFrame;
/*Now interpert the file data */
		// Grab the first line (containing all keywords)
	Buffer->GetLine(LineText);
	LineLength = strlen(LineText);

	LinePos = FindKeyWord(LineText, "NATOMS", 6);
	if (LinePos >= 0) {
		LinePos += 6;
		iscanerr = sscanf(&LineText[LinePos], "%1s%ld", token, &fileAtoms);
		if (iscanerr != 2) return 0;
	} else return 0;	// NATOMS keyword not found!
	LinePos = FindKeyWord(LineText, "NKINDS", 6);
	if (LinePos >= 0) {
		LinePos += 6;
		if (sscanf(&LineText[LinePos], "%1s%ld", token, &nkinds) != 2) throw DataError();
	}
	LinePos = FindKeyWord(LineText, "NBONDS", 6);
	if (LinePos >= 0) {
		LinePos += 6;
		if (sscanf(&LineText[LinePos], "%1s%ld", token, &fileBonds) != 2) throw DataError();
	}
	LinePos = FindKeyWord(LineText, "MODE", 4);
	if (LinePos >= 0) {
		LinePos += 4;
		if (sscanf(&LineText[LinePos], "%1s%ld", token, &Mode) != 2) throw DataError();
	}
	LinePos = FindKeyWord(LineText, "BNDLENGTH", 9);
	if (LinePos >= 0) {
		LinePos += 9;
		if (sscanf(&LineText[LinePos], "%1s%f", token, &BondLength) != 2) throw DataError();
	}
	LinePos = FindKeyWord(LineText, "BONDLENGTH", 10);
	if (LinePos >= 0) {
		LinePos += 10;
		if (sscanf(&LineText[LinePos], "%1s%f", token, &BondLength) != 2) throw DataError();
	}

	if (fileAtoms <= 0) {			/* There don't appear to be any atoms to read in ???*/
		AbortOpen("NATOMS keyword missing. Are you sure this is a Molplt file\? Open file aborted.");
		return 0;
	}
		//Allocate frame memory
	if (!MainData->SetupFrameMemory(fileAtoms, fileBonds)) throw MemoryError();
			// The second line is just a description so copy it to a string
	Buffer->GetLine(LineText);
	MainData->SetDescription(LineText);

	//Need to keep the single mode storage separated off as the AddAtom function will delete it
	//from the Frame record otherwise.
	std::unique_ptr<VibRec> Mode1Vibs;
	if (Mode == -1) {
		Mode1Vibs = std::make_unique<VibRec>(1, fileAtoms);
	}
	Buffer->SkipnLines(nkinds);

// read in the coords and atomtypes
	for (j=0; j<fileAtoms; ++j) {			// loop over the number of atoms
			int AtomType;
			CPoint3D Pos, Vector;

		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
		{ throw UserCancel();}
		Buffer->GetLine(LineText);
		test = ParseCartLine(LineText, &AtomType, &Pos, &Vector, Mode);
		
		if (AtomType==-1) {	//invalid atom type
				//Choices would seem to be to punt and abort or change to some sort of valid type
				mmp::RefuseLine(*Buffer, LineText, "expected an atom and its x, y and z");
		} 
		if (test<0) {
			mmp::RefuseLine(*Buffer, LineText, "expected an atom and its x, y and z");
		}
		if (AtomType > 115) {
			if (Mode < 0) {
				mmp::RefuseLine(*Buffer, LineText,
								"special atoms cannot be used with normal modes");
			}
			if (AtomType > 255) {
				if (((AtomType - 255) < 1)||((AtomType - 255) > fileAtoms)) {
					mmp::RefuseLine(*Buffer, LineText,
									"the special atom refers to an atom that does not exist");
				}
			}
		}
		if (Mode == -1) {	//mass weight the normal mode
			Mode1Vibs->NormMode[j].x = Vector.x*Prefs->GetSqrtAtomMass(AtomType-1);
			Mode1Vibs->NormMode[j].y = Vector.y*Prefs->GetSqrtAtomMass(AtomType-1);
			Mode1Vibs->NormMode[j].z = Vector.z*Prefs->GetSqrtAtomMass(AtomType-1);
		}
		lFrame->AddAtom(AtomType, Pos);
		//The offset belongs to the atom, which has to exist first
		if ((AtomType > 115)&&!lFrame->AddSpecialAtom(Vector, j)) throw MemoryError();
		MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.x));
		MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.y));
		MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.z));
	}
	if (Mode1Vibs) lFrame->Vibs = std::move(Mode1Vibs);

	if (fileBonds > 0) {						/* read in the array of bonds */
		long	ibond=-1, temp;
		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "BONDATOMS", 9);
		if (LinePos >= 0) {
			LinePos += 9;
			LineLength = strlen(LineText);
			for (j=0; j<(2*fileBonds); ++j) {
				while (LineText[LinePos] && ((LineText[LinePos] < '0')||
						(LineText[LinePos] > '9'))) ++LinePos;
				while (LinePos >= LineLength) {	//EOL reached try getting a new line
					FileOffset CurrentPos = Buffer->GetFilePos();
					Buffer->GetLine(LineText);
					if ((-1<FindKeyWord(LineText, "ATOMIC", 6))||
						(-1<FindKeyWord(LineText, "MODE", 4))) {
						Buffer->SetFilePos(CurrentPos);
						break;
					}
					LinePos = 0;
					LineLength = strlen(LineText);
					while (LineText[LinePos] && ((LineText[LinePos] < '0')||
							(LineText[LinePos] > '9'))) ++LinePos;
				}
				if (LinePos < LineLength) {
					iscanerr = sscanf(&LineText[LinePos], "%ld%n", &temp, &nchar);
					if (iscanerr != 1) mmp::RefuseLine(*Buffer, LineText, "expected bonded atoms");
					LinePos += nchar;
					if ((temp >= 1)&&(temp <= lFrame->GetNumAtoms())) {
						temp--;
						if (ibond == -1) ibond = temp;
						else {
							lFrame->AddBond(ibond, temp);
							ibond = -1;		//reset ibond for the next bond pair
						}
					} else
						mmp::RefuseLine(*Buffer, LineText,
										"atom " + std::to_string(temp) +
											" of a bond does not exist");
				} else
					mmp::RefuseLine(*Buffer, LineText,
									"expected " + std::to_string(fileBonds) + " bonds, found " +
										std::to_string(j / 2));
			}
		} else {
			mmp::RefuseLine(*Buffer, LineText, "expected BONDATOMS");
		}
	}
	if ((BondLength > 0.0)||(Prefs->GetAutoBond())) {
		Prefs->SetMaxBondLength(BondLength);
		lFrame->SetBonds(Prefs, false, ProgressInd);
	}
	if (Mode > 0) {
		nkinds = 3*(lFrame->GetNumAtoms());		/* In general there will be 3N normal modes */
		MainData->cFrame->Vibs = std::make_unique<VibRec>(nkinds, fileAtoms);
		VibRec * lVibs = MainData->cFrame->Vibs.get();
		catm = 0;
		ii=0;
		try {
					/* Now locate the first frequency (skipping the atomic masses) */
			FileOffset CurrentPos = Buffer->GetFilePos();
			Buffer->GetLine(LineText);
			while (-1>=FindKeyWord(LineText, "MODE", 4)) {
				CurrentPos = Buffer->GetFilePos();
				Buffer->GetLine(LineText);
			}
			Buffer->SetFilePos(CurrentPos);

			for (; ii < (3*(lFrame->GetNumAtoms())); ++ii) {
				/* Allow user cancels */
				if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
					{ throw UserCancel();}
				Buffer->GetLine(LineText);
				for (j=0; LineText[j] && (LineText[j] != '='); ++j) ;
				if (LineText[j] != '=') break;	/* no more frequencies so quit */
				if (sscanf(&LineText[j + 1], "%s", KeyWord) != 1) throw DataError();
				LineLength = strlen(KeyWord);
	/*Check to see if the first character is a '-' if so change it to an 'i' since it really is an
	imaginary mode and because the menu manager will think it means create a divider in the menu instead
	of a regular text item */
				if (KeyWord[0] == '-') KeyWord[0] = 'i';
				lVibs->Frequencies.push_back(std::string(KeyWord));

				for (j=0; j < (lFrame->GetNumAtoms()); ++j) {
					Buffer->GetLine(LineText);
					iscanerr = sscanf(LineText, "%f%f%f", &((lVibs->NormMode[catm]).x),
						&((lVibs->NormMode[catm]).y), &((lVibs->NormMode[catm]).z));
					if (iscanerr != 3) {			/*Uh Ohh looks like there was a problem reading the file*/
						mmp::RefuseLine(*Buffer, LineText,
										"expected the x, y and z of a normal mode");
					}
					(lVibs->NormMode[catm]).x *= (Prefs->GetSqrtAtomMass((lFrame->Atoms[j].Type)-1));
					(lVibs->NormMode[catm]).y *= (Prefs->GetSqrtAtomMass((lFrame->Atoms[j].Type)-1));
					(lVibs->NormMode[catm]).z *= (Prefs->GetSqrtAtomMass((lFrame->Atoms[j].Type)-1));
					++catm;
				}
			}
		} catch (const FileError &) {
			//A file may have fewer modes than there could be, but not end inside one
			if (static_cast<long>(lVibs->Frequencies.size()) > ii) throw;
		}
		lVibs->NumModes = ii;
		if (lVibs->NumModes < 3*lFrame->GetNumAtoms())	/* Downsize the frequency storage to the size actually used */
			lVibs->Resize(lFrame->GetNumAtoms());
	}
	if (lFrame->Vibs) {
		lFrame->Vibs->CurrentMode = Mode - 1;
		if (lFrame->Vibs->CurrentMode < 0 || lFrame->Vibs->CurrentMode >= lFrame->Vibs->NumModes)
			lFrame->Vibs->CurrentMode = 0;
		MainData->SetDrawMode(true);
	}
	if (!lFrame->SpecialAtoms.empty())	MainData->SetSpecialAtomDrawMode(true);

	return 1;
} /* OpenMolPlt */
