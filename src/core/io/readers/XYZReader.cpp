/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* XYZ file reader.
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
#include <cmath>

#if defined(WIN32)
#undef AddAtom
#endif

namespace {

/// The number after a word "E" followed by "=", as in the comment lines
/// "step 1  E =  -76.1 Hartree" of metalquicha and terco trajectories.
bool ReadEnergyAfterE(const char * line, double & energy) {
	for (const char * p = strchr(line, 'E'); p; p = strchr(p + 1, 'E')) {
		if (p != line && p[-1] != ' ' && p[-1] != '\t') continue;
		const char * after = p + 1 + strspn(p + 1, " \t");
		if (*after != '=') continue;
		double value;
		if (sscanf(after + 1, "%lf", &value) != 1 || !std::isfinite(value)) return false;
		energy = value;
		return true;
	}
	return false;
}

} // namespace

long FileReader::OpenXYZFile(BufferFile * Buffer) {
	char	Line[kMaxLineLength];
	long	nAtoms,i;
	short	scanerr;

	ProgressInd->ChangeText("Reading XYZ file...");
	Frame * lFrame = MainData->cFrame;
		//1st line contains the number of atoms
	Buffer->GetLine(Line);
	scanerr = sscanf(Line, "%ld", &nAtoms);
	if ((scanerr!=1)||(nAtoms<=0)) {
		LogMessage("XYZ files must have an integer representing the number of atoms on the first line of the file.");
		throw DataError();
	}
	Buffer->GetLine(Line);
		//allocate memory for the atoms
	if (lFrame->GetNumAtoms() > 0) {	//If there are already atoms treat as an append
		lFrame = MainData->AddFrame(nAtoms,0);
	} else {
		if (!MainData->SetupFrameMemory(nAtoms, 0)) throw MemoryError();
		MainData->SetDescription(Line);
	}
	//Attempt to parse an energy from the title line, first as the first part of the line
	double temp;
	int c = sscanf(Line,"%lf", &temp);
	if (c==1) lFrame->SetEnergy(temp);
	else {
		//if that fails look for VB2000 style output of the form:
		//REACTOR RUN - POINT NUMBER 02    Energy =     -74.99581248
		if (::ReadDoubleKeyword(Line, "ENERGY", temp) || ReadEnergyAfterE(Line, temp)) {
			lFrame->SetEnergy(temp);
		}
	}
	//lFrame is the current frame here and below
	if (MainData->GetPreviousFramePtr())
		lFrame->time = MainData->GetPreviousFramePtr()->GetTime() + 1;
	else
		lFrame->time = 0;
	long DRCnSkip = Prefs->GetDRCSkip(), nSkip=0;
		bool Done=false;
		bool RdPoint = true;
	try {
		while (!Done) {
			Done = true;
			if (RdPoint) {
				std::unique_ptr<VibRec> lVibs;
				for (i=0; i<nAtoms; ++i) {
						int AtomType, test;
						CPoint3D Pos, Vector;

					Buffer->GetLine(Line);
					test = ParseCartLine(Line, &AtomType, &Pos, &Vector, -1);
					
					if (test==-1) {	//invalid atom type
						LogMessage("Error: An invalid Atom Type was encountered in the atom list.");
						throw DataError();
					} else if (test<0) {//other invalid data was encountered
						LogMessage("An error occured while reading the file. Open File Aborted!");
						throw DataError();
					}
					if (AtomType > 115) {
						if (AtomType > 255) {
							if (((AtomType - 255) < 1)||((AtomType - 255) > nAtoms)) {
								LogMessage("Invalid atom number detected in special atom list.");
								throw DataError();
							}
						}
					} else if (test == 7) {	//mass weight the normal mode
						if (i==0) {
							lVibs = std::make_unique<VibRec>(1, nAtoms);
						}
						if (lVibs) {
							lVibs->NormMode[i].x = Vector.x*Prefs->GetSqrtAtomMass(AtomType-1);
							lVibs->NormMode[i].y = Vector.y*Prefs->GetSqrtAtomMass(AtomType-1);
							lVibs->NormMode[i].z = Vector.z*Prefs->GetSqrtAtomMass(AtomType-1);
						}
					}
					lFrame->AddAtom(AtomType, Pos);
					//The offset belongs to the atom, which has to exist first
					if ((AtomType > 115)&&!lFrame->AddSpecialAtom(Vector, i)) {
						throw MemoryError();
					}
					MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.x));
					MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.y));
					MainData->MaxSize = std::max(MainData->MaxSize, fabs(Pos.z));
				}
				if (lVibs) lFrame->Vibs = std::move(lVibs);
				if (Prefs->GetAutoBond())	//setup bonds, if needed
					lFrame->SetBonds(Prefs, false, ProgressInd);
			}
			FileOffset cPos = Buffer->GetFilePos();
			FileOffset fileLength = Buffer->GetFileLength();
			if (cPos < fileLength) {	//If we haven't reached the end of the file
				Buffer->GetLine(Line);	//check to see if another frame is available
				scanerr = sscanf(Line, "%ld", &nAtoms);
				if ((scanerr==1)&&(nAtoms>0)) {
					if (nSkip >= DRCnSkip) {
						nSkip = 0;
						RdPoint = true;
						lFrame = MainData->AddFrame(nAtoms,0);
						if (!lFrame) throw MemoryError();
						lFrame->time = MainData->GetPreviousFramePtr()->GetTime() + 1;
						Buffer->GetLine(Line);
						//Attempt to parse an energy from the title line, first as the first part of the line
						c = sscanf(Line,"%lf", &temp);
						if (c==1) lFrame->SetEnergy(temp);
						else {
							//if that fails look for VB2000 style output of the form:
							//REACTOR RUN - POINT NUMBER 02    Energy =     -74.99581248
							if (::ReadDoubleKeyword(Line, "ENERGY", temp) ||
								ReadEnergyAfterE(Line, temp)) {
								lFrame->SetEnergy(temp);
							}
						}
						if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
					} else {
						++nSkip;
						Buffer->SkipnLines(nAtoms+1);
						RdPoint = false;
					}
					Done = false;
				}
			}
		}
	} catch (const DataError & /*Error*/) {
		//attempt to save part of file
		if (MainData->GetNumFrames() > 1) {
			MainData->DeleteFrame();
		}
		LogMessage("Error while parsing file. Partial file may be valid.");
	}
	return 1;
}

