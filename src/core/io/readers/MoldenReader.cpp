/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Molden file reader.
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
#include "LineScan.h"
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

namespace {
/// Whether the keyword (in capitals) is anywhere in the file; keeps the position in the file.
bool Contains(BufferFile * Buffer, const char * keyword) {
	const long position = Buffer->GetFilePos();
	Buffer->SetFilePos(0);
	const bool found = Buffer->LocateKeyWord(keyword, strlen(keyword), -1);
	Buffer->SetFilePos(position);
	return found;
}

/// orca_2mkl names itself in the title.
bool IsWrittenByORCA(BufferFile * Buffer) { return Contains(Buffer, "ORCA_2MKL"); }

/// Which shells of the orbitals are spherical harmonics, from the [5D] family of sections. They
/// may come before or after the basis set.
MolDenFunctions FindMolDenFunctions(BufferFile * Buffer) {
	MolDenFunctions functions;
	const bool d5f7 = Contains(Buffer, "[5D]") || Contains(Buffer, "[5D7F]");
	functions.spherical[DShell] = d5f7 || Contains(Buffer, "[5D10F]");
	functions.spherical[FShell] = d5f7 || Contains(Buffer, "[7F]");
	functions.spherical[GShell] = Contains(Buffer, "[9G]");
	// The format has no h and i functions. The programs that write them (ORCA, Psi4, PySCF) do so
	// without a section of their own, and use one kind for g and above.
	functions.spherical[HShell] = functions.spherical[GShell] || Contains(Buffer, "[11H]");
	functions.spherical[IShell] = functions.spherical[HShell] || Contains(Buffer, "[13I]");
	functions.orcaSigns = IsWrittenByORCA(Buffer);
	return functions;
}
} // namespace

long FileReader::OpenMoldenFile(BufferFile * Buffer) {
	char	LineText[kMaxLineLength];
	Frame * lFrame = MainData->cFrame;
	Buffer->SetFilePos(0);
	if (Buffer->LocateKeyWord("[GEOMETRIES]", 12, -1)) {	//both formats use Angstroms
		Buffer->GetLine(LineText);
		if (FindKeyWord(LineText, "XYZ", 3) >= 0) { //cartesian coordinates
												   // XYZ format looks like
												   //   #_of_atoms
												   //  title often containing "scf done: energy"
												   //  one line for each atom in the form "symbol x y z"
			while (Buffer->GetFilePos() < Buffer->GetFileSize()) {
				Buffer->GetLine(LineText);
				int atmCount=0;
				if (sscanf(LineText, "%d", &atmCount) == 1) {
					if (atmCount <= 0) break;
					Buffer->GetLine(LineText);
					if (lFrame->GetNumAtoms() > 0) {
						float t = lFrame->time;
						lFrame = MainData->AddFrame(atmCount, 0);
						lFrame->time = t+1;
					}
					long epos = FindKeyWord(LineText, "DONE:", 5);
					if (epos > 0) {
						lFrame->Energy = mmp::DoubleAt(LineText, epos + 5).value_or(lFrame->Energy);
					}
					for (int iatm=0; iatm<atmCount; ++iatm) {
						unsigned char token[kMaxLineLength];
						CPoint3D	pos;
						Buffer->GetLine(LineText);
						int rdcount = sscanf(LineText, "%s %f %f %f", token, &(pos.x), &(pos.y), &(pos.z));
						const int atomnum = (rdcount == 4) ? SetAtomType(token) : -1;
						if (atomnum < 1)
							mmp::RefuseLine(*Buffer, LineText,
											"expected an element and its x, y and z");
						lFrame->AddAtom(atomnum, pos);
					}
					if (Prefs->GetAutoBond())
						lFrame->SetBonds(Prefs, false, ProgressInd);
				} else break;
			}
		} else if (FindKeyWord(LineText, "ZMAT", 4) >= 0) {	//GAMESS-UK style z matrix
			while (Buffer->GetFilePos() < Buffer->GetFileSize()) {
				Buffer->GetLine(LineText);
				if (FindKeyWord(LineText, "ZMAT", 4) >= 0) {
					Buffer->BackupnLines(1);
					if (lFrame->GetNumAtoms() > 0) {
						float t = lFrame->time;
						lFrame = MainData->AddFrame(lFrame->GetNumAtoms(), 0);
						lFrame->time = t+1;
					}
					MainData->ParseGAMESSUKZMatrix(Buffer, Prefs);
					if (lFrame->GetNumAtoms() == 0) break;
					if (Prefs->GetAutoBond())
						lFrame->SetBonds(Prefs, false, ProgressInd);
				} else break;
			}
		}	//else there is some undocumented type...
		Buffer->SetFilePos(0);
		if (Buffer->LocateKeyWord("[GEOCONV]", 9, -1)) {
			Buffer->SkipnLines(1);
			bool good = true;
			while (good && (Buffer->GetFilePos() < Buffer->GetFileSize())) {
				good = false;
				Buffer->GetLine(LineText);
				if (FindKeyWord(LineText, "ENERGY", 6) == 0) {
					good = true;
					int iframe = 1;
					MainData->SetCurrentFrame(iframe);
					Buffer->GetLine(LineText);
					while (sscanf(LineText, "%lf", &MainData->cFrame->Energy) == 1) {
						++iframe;
						if (iframe > MainData->GetNumFrames()) break;
						MainData->SetCurrentFrame(iframe);
						Buffer->GetLine(LineText);
					}
					if (iframe <= MainData->GetNumFrames()) Buffer->BackupnLines(1);
				} else if (FindKeyWord(LineText, "MAX-FORCE", 9) == 0) {
					good = true;
					int iframe = 1;
					MainData->SetCurrentFrame(iframe);
					Buffer->GetLine(LineText);
					float val;
					while (sscanf(LineText, "%f", &val) == 1) {
						MainData->cFrame->SetMaximumGradient(val);
						++iframe;
						if (iframe > MainData->GetNumFrames()) break;
						MainData->SetCurrentFrame(iframe);
						Buffer->GetLine(LineText);
					}
					if (iframe <= MainData->GetNumFrames()) Buffer->BackupnLines(1);
				} else if (FindKeyWord(LineText, "RMS-FORCE", 9) == 0) {
					good = true;
					int iframe = 1;
					MainData->SetCurrentFrame(iframe);
					Buffer->GetLine(LineText);
					float val;
					while (sscanf(LineText, "%f", &val) == 1) {
						MainData->cFrame->SetRMSGradient(val);
						++iframe;
						if (iframe > MainData->GetNumFrames()) break;
						MainData->SetCurrentFrame(iframe);
						Buffer->GetLine(LineText);
					}
					if (iframe <= MainData->GetNumFrames()) Buffer->BackupnLines(1);
				}
			}
			MainData->SetCurrentFrame(MainData->GetNumFrames());
		}
	}
	Buffer->SetFilePos(0);
	// Now look for the ATOMS keyword to use as coordinates for any MOs 
	if (Buffer->LocateKeyWord("[ATOMS]", 7, -1)) {
		float unitConv = 1.0f;	//default to angstroms
		Buffer->GetLine(LineText);
		if (FindKeyWord(LineText, "AU", 2) > 0) unitConv = kBohr2AngConversion;
		if (lFrame->GetNumAtoms() > 0) lFrame = MainData->AddFrame(lFrame->GetNumAtoms(), 0);
		//ugh why does everybody have to create their own cartesian format...
		Buffer->GetLine(LineText);
		while ((FindKeyWord(LineText, "[", 1) < 0)&&(Buffer->GetFilePos()<Buffer->GetFileSize())) {
			char	token[kMaxLineLength];
			int atomNum, junk;
			CPoint3D pos;
			//name # atomic_# x y z
			int count = sscanf(LineText, "%s %d %d %f %f %f", token, &junk, &atomNum,
							   &(pos.x), &(pos.y), &(pos.z));
			pos *= unitConv;
			if ((count == 6)&&((atomNum>0)&&(atomNum<120))) {
				lFrame->AddAtom(atomNum, pos);
			} else {
				mmp::RefuseLine(*Buffer, LineText,
								"expected an atom's name, number, element, x, y and z");
			}
			Buffer->GetLine(LineText);
		}
		Buffer->SetFilePos(0);
		if (Prefs->GetAutoBond())
			lFrame->SetBonds(Prefs, false, ProgressInd);
		//Now look for a basis set
		//MacMolPlt only supports GTOs so we don't even look for the STO keyword
		if (Buffer->LocateKeyWord("[GTO]", 5, -1)) {
				//We really don't know how many shells there will be so this is just
				//a rough estimate.
				auto lbasis =
					std::make_unique<BasisSet>(lFrame->GetNumAtoms(), 5 * lFrame->GetNumAtoms());
				if (lbasis->ReadMolDenBasisSet(Buffer, lFrame->GetNumAtoms())) {
					lbasis->NormalizeMolDenContractions(IsWrittenByORCA(Buffer));
					MainData->Basis = std::move(lbasis);
					MainData->Basis->Normalize(false, false);
				}
		}
		if (MainData->Basis) { //look for orbitals if we have a basis set
			const MolDenFunctions functions = FindMolDenFunctions(Buffer);
			if (Buffer->LocateKeyWord("[MO]", 4, -1)) {
				Buffer->SkipnLines(1);
				lFrame->ReadMolDenOrbitals(Buffer, *MainData->Basis, functions);
			}
		}
	}
	Buffer->SetFilePos(0);
	if (Buffer->LocateKeyWord("[FR-COORD]", 10, -1)) {	//FR-COORD section is coordinates for frequencies
														//The units are bohr throughout
		if (lFrame->GetNumAtoms() > 0) lFrame = MainData->AddFrame(lFrame->GetNumAtoms(), 0);
		Buffer->SkipnLines(1);
		Buffer->GetLine(LineText);
		while ((LineText[0] != '[')&&(Buffer->GetFilePos()<Buffer->GetFileSize())) {
			unsigned char	token[kMaxLineLength];
			CPoint3D pos;
			//name x y z
			int rdcount = sscanf(LineText, "%s %f %f %f", token, &(pos.x), &(pos.y), &(pos.z));
			pos *= kBohr2AngConversion;
			if (!IsBlank(LineText)) {
				const int atomnum = (rdcount == 4) ? SetAtomType(token) : -1;
				if (atomnum < 1)
					mmp::RefuseLine(*Buffer, LineText, "expected an element and its x, y and z");
				lFrame->AddAtom(atomnum, pos);
			}
			Buffer->GetLine(LineText);
		}
		Buffer->SetFilePos(0);
		if (lFrame->GetNumAtoms() > 0) {
			if (Prefs->GetAutoBond())
				lFrame->SetBonds(Prefs, false, ProgressInd);
			if (Buffer->LocateKeyWord("[FREQ]", 6, -1)) {
				lFrame->ParseMolDenFrequencies(Buffer, Prefs);
			}
		}
	}
	
	return 1;
}

