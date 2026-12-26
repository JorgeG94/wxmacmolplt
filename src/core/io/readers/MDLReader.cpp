/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* MDL mol file reader.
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

#if defined(WIN32)
#undef AddAtom
#endif


/**
 * Parses the MDL Mol Format (just atoms). 
 * @param Buffer A BufferFileObject which the MDL mol file is buffered into
 * @return Returns 1 upon open success or 0 on error or failure to open
 */
long FileReader::OpenMDLMolFile(BufferFile * Buffer) {
	char Line[kMaxLineLength], partA[16], partB[16], partC[16];
	long	nAtoms, nBonds;
	short	scanerr;
// parts of this are a bit gross since the MDL format is fixed format without
// whitespace in between the fields.

	ProgressInd->ChangeText("Reading MDL MolFile...");
	Frame * lFrame = MainData->cFrame;

	Buffer->GetLine(Line);	//The first Line is a comment/compound name line
	MainData->SetDescription(Line);
	Buffer->GetLine(Line);	//The second line can (optionally) contain program and energy data
	long LineLength = strlen(Line);
	if (LineLength > 34) {
		double	energy;
		if (1==sscanf(&(Line[34]), "%lf", &energy))
			lFrame->Energy = energy;
	}
	Buffer->SkipnLines(1);	//third line for comments (unused here)
	Buffer->GetLine(Line);	//atom/bond counts
	partA[0] = Line[0]; partA[1] = Line[1]; partA[2]=Line[2]; partA[3]='\0';
	partB[0] = Line[3]; partB[1] = Line[4]; partB[2]=Line[5]; partB[3]='\0';
	scanerr = sscanf(partA, "%3ld", &nAtoms);
	scanerr += sscanf(partB, "%3ld", &nBonds);
	if (scanerr!=2 || nAtoms <= 0) {
		mmp::RefuseLine(*Buffer, Line, "expected the numbers of atoms and bonds");
	}
	MainData->SetupFrameMemory(nAtoms, nBonds);
		long i;
	for (i=0; i<nAtoms; ++i) {
			CPoint3D tPt;
			char	token[5];
				//Atom line format:  "%10f%10f%10f %3s"
		Buffer->GetLine(Line);
		if (strlen(Line) <= 31) mmp::RefuseLine(*Buffer, Line, "expected x, y, z and an element");
		for (int ia=0; ia<10; ++ia) partA[ia] = Line[ia];
		partA[10] = '\0';
		scanerr = sscanf(partA, "%10f", &tPt.x);
		for (int ib=0; ib<10; ++ib) partB[ib] = Line[ib+10];
		partB[10] = '\0';
		scanerr += sscanf(partB, "%10f", &tPt.y);
		for (int ic=0; ic<10; ++ic) partC[ic] = Line[ic+20];
		partC[10] = '\0';
		scanerr += sscanf(partC, "%10f", &tPt.z);
		scanerr += sscanf(&(Line[31]), "%3s", token);
		const int AtomType = (scanerr == 4) ? SetAtomType((unsigned char *)token) : -1;
		if (AtomType < 1) mmp::RefuseLine(*Buffer, Line, "expected x, y, z and an element");
		lFrame->AddAtom(AtomType, tPt);
	}
	if (nBonds > 0) {
		for (i=0; i<nBonds; ++i) {
			long type, a1, a2;
			Buffer->GetLine(Line);	//Bonds format: "%3ld%3ld%3ld"
			if (strlen(Line) <= 6) mmp::RefuseLine(*Buffer, Line, "expected a bond");
			partA[0] = Line[0]; partA[1] = Line[1]; partA[2]=Line[2]; partA[3]='\0';
			partB[0] = Line[3]; partB[1] = Line[4]; partB[2]=Line[5]; partB[3]='\0';
			partC[0] = Line[6]; partC[1] = Line[7]; partC[2]=Line[8]; partC[3]='\0';
			scanerr = sscanf(partA, "%3ld", &a1);
			scanerr += sscanf(partB, "%3ld", &a2);
			scanerr += sscanf(partC, "%3ld", &type);
			if (!(scanerr == 3 && a1 > 0 && a2 > 0 && a1 <= nAtoms && a2 <= nAtoms && a1 != a2))
				mmp::RefuseLine(*Buffer, Line, "expected a bond between two of the atoms");
			lFrame->AddBond(a1 - 1, a2 - 1);
			if (type > 3) type = 1;
			if (type < 1) type = 1;
			lFrame->SetBondOrder(lFrame->GetNumBonds() - 1, (BondOrder)type);
		}
	}

	return 1;
}
