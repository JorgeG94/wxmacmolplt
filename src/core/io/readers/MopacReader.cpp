/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* MOPAC input (.mop) and archive (.arc) reader.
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
#include "Log.h"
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
  * Adds support for opening the MoPac zMatrix MOP and mop file types, and
  * MoPac archive output ARC and arc files.
  * @param Buffer A BufferFileObject that the .MOP or .mop file is buffereid.
  * @param fileType A char indicating whether the file is a MOP or ARC file.
  * into to make parsing the file easier.  See the BufferFile object for 
  * valid BufferFile operations. Parsing code adapted from 
  * MoleculeData::ParseMOPACZMatrix.
  * @return Returns 1 upon open success or 0 on error or failure to open
*/
long FileReader::OpenMOPACFile(BufferFile * Buffer, TextFileType fileType) {
	// buffer line for text to be scanned while parsing
	char		Line[kMaxLineLength];
	// placeholder for traversing file sections in Buffer
	FileOffset	startOfAtoms = 1;
	// # of tokens sucessfully read in a sscanf call, # line of atoms read 
	int			scanCount = 0, iLine = 0;
	// vars for holding sscanf read, borrowing some from ParseMOPACZMatrix()
	CPoint3D	pos = CPoint3D(0.0f, 0.0f, 0.0f);	// just a placeholder
	char		symbol[4];	// This could probably safely be 2-3 chars long
	float		bondLength = -0.1f, bondAngle = 0.0f, bondDihedral = 0.0f;
	// sane defaults to avoid accessing unassigned variables
	long		nAtoms = 0;
	int j1 = -1, j2 = -1, j3 = -1, con1, con2, con3, AtomType = -1;

	ProgressInd->ChangeText("Reading MOPAC file...");
	Frame *lFrame = MainData->cFrame;
	//zero out initial symbol
	memset((void *)symbol, 0, (size_t)(4*sizeof(char)));
	
	// file is of type ARC
	if (fileType == MOPACarcFile) {
		// Get to the right part of the file
		Buffer->LocateKeyWord("DATE:", 5);
		Buffer->SkipnLines(1);
		Buffer->LocateKeyWord("DATE:", 5);
		Buffer->SkipnLines(1);
	}
	// file is of type MOP
	else if (fileType == MOPACmopFile) 
		// skip descriptions, MoPac parms and goto start of atoms
		Buffer->SkipnLines(3);	
	else
		return 0;	// quit 'cause we don't know what kind of file we were passed
	
	startOfAtoms = Buffer->GetFilePos();
	// Count the number of Atoms
	while (Buffer->GetFilePos()	< Buffer->GetFileLength()) {
		Buffer->GetLine(Line);
		scanCount = sscanf(Line, "%3s %f %d %f %d %f %d %d %d %d", symbol, &bondLength,
					&j1, &bondAngle, &j2, &bondDihedral, &j3, &con1, &con2, &con3);
		// The last atom in the list may be a duplicate of the
		// first atom in the list and needs to be ignored
		if (scanCount > 2 && nAtoms > 1 && bondLength < 0.00001) break;
		// otherwise, it is [probably] a new atom
		if ((scanCount > 9 && nAtoms > 2) || (scanCount > 4 && nAtoms == 2) ||
			(scanCount > 6 && nAtoms == 1) || (scanCount > 4 && nAtoms == 0))
			++nAtoms;
		else {
			//The atoms end at a blank line, or at one of zeros
			if (!IsBlank(Line) && !((scanCount > 1) && (bondLength < 0.00001)))
				mmp::RefuseLine(*Buffer, Line, "expected an atom of a z-matrix");
			break;
		}
	}
	if (nAtoms < 1) throw DataError("the file has no z-matrix where one is expected");
	// atoms are now counted; go back to atoms' start for actual parsing
	Buffer->SetFilePos(startOfAtoms);
	
	// data in this file will be treated as a zMatrix 
	// cartesian mop files exist, but usually have a different extension
	if (!(MainData->IntCoords)) 
		MainData->IntCoords = std::make_unique<Internals>();
	MOPacInternals * mInts = MainData->IntCoords->GetMOPacStyle();
	if (!mInts) {
		MainData->IntCoords->CreateMOPacInternals(3*nAtoms);
		mInts = MainData->IntCoords->GetMOPacStyle();
	}
	float unitConversion = 1.0f;
	if (MainData->InputOptions && MainData->InputOptions->Data->GetUnits()) 
		unitConversion = kBohr2AngConversion;

	// Get and add atoms (parsing) loop
	std::vector<long> dummies;
	while (iLine < nAtoms) {
		con1 = -1;	// Default Values
		con2 = -1;
		con3 = -1;
		Buffer->GetLine(Line);
		scanCount = sscanf(Line, "%3s %f %d %f %d %f %d %d %d %d", symbol, &bondLength, 
					&j1, &bondAngle, &j2, &bondDihedral, &j3, &con1, &con2, &con3);
		if (scanCount < 1) mmp::RefuseLine(*Buffer, Line, "expected an atom of a z-matrix");
		// Get type of atom by atomic symbol and add it to fram (dummy position 0,0,0)
		if (IsDummyAtomLabel(symbol)) dummies.push_back(iLine);
		AtomType = SetAtomType((unsigned char *)symbol);
		if (AtomType < 0) mmp::RefuseLine(*Buffer, Line, "the element is unknown");
		lFrame->AddAtom(AtomType, pos);
		if (iLine > 0) {
			if (scanCount < 2) mmp::RefuseLine(*Buffer, Line, "expected a bond length");
			if (iLine == 1)	//the second atom will specify only the bond length
				con1 = 1;
			// 3rd Line and beyond (iLine == 2 and up)
			else {
				if ((iLine == 2) && //For the third atom the connectivity is optional
					!MOPacInternals::ThirdAtomConnections(scanCount, bondDihedral, j3, con1, con2))
					mmp::RefuseLine(*Buffer, Line, "the atom's connections are incomplete");
			}
			if (bondLength < 0.00001)
				mmp::RefuseLine(*Buffer, Line, "the bond length is not positive");
			// reduce values by 1 because our indexing starts at 0 not 1
			con1--;
			con2--;
			con3--;
			//each connection the line needs has to name an atom above it
			const auto earlier = [iLine](int connection) {
				return (connection >= 0) && (connection < iLine);
			};
			if (!earlier(con1) || ((iLine > 1) && !earlier(con2)) ||
				((iLine > 2) && !earlier(con3)))
				mmp::RefuseLine(*Buffer, Line, "the atom refers to an atom that is not above it");
			// store connections and coordinates
			mInts->AddInternalCoordinate(iLine, con1, 0, bondLength*unitConversion);
			if (iLine > 1) {
				mInts->AddInternalCoordinate(iLine, con2, 1, bondAngle);
				if (iLine > 2)
					mInts->AddInternalCoordinate(iLine, con3, 2, bondDihedral);
			}
		}
		++iLine;
	} // end parsing loop
	// now convert the set of internals into cartesians
	// this caused some segfaults in testing, but probably due to bad files
	MainData->PlaceZMatrixAtoms(*mInts, dummies, Prefs);
	// Setup bonds, if needed													
	if (Prefs->GetAutoBond())
		lFrame->SetBonds(Prefs, true, ProgressInd);
	return 1;	// OpenMOPACFile success
}

