/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	FrameVibrations.cpp

	Frame methods that read normal modes and frequencies. Split out of
	Frame.cpp.
*/

#include "Globals.h"
#include "GlobalExceptions.h"
#include "Log.h"
#include "MyTypes.h"
#include "myFiles.h"
#include "Frame.h"
#include "Progress.h"
#include "Prefs.h"
#include "Gradient.h"
#include "AtomTypeList.h"
#include "StringFormat.h"
#include <string.h>
#include <new>
#include <ctype.h>
#include "MoleculeOwner.h"
#include <algorithm>

#if defined(WIN32)
#undef AddAtom
#endif


//Read in the full set of normal modes, if present from a GAMESS log file
void Frame::ParseNormalModes(BufferFile * Buffer, Progress * ProgressInd, WinPrefs * Prefs) {

	try {//catch errors locally
		if (Buffer->LocateKeyWord("NORMAL COORDINATE ANALYSIS", 25)) {
			//If there are no normal modes we just fall out the bottom and return
			ProgressInd->ChangeText("Reading Normal Modes");
			if (!ProgressInd->UpdateProgress((100*Buffer->GetFilePos())/Buffer->GetFileLength()))
				{throw UserCancel();}
				
				//If this is a SIMOMM run then only the MM atoms have modes and are assumed
				//to be first in the atom list.
				//Update! Apparently the current code does print out any vibration information
				//for any MM atoms.
			long NumSIMOMMAtoms = GetNumMMAtoms();
			long NumModes = 3*GetNumAtoms();
			long NumActiveAtoms = GetNumAtoms();
			if (NumSIMOMMAtoms > 0) {
				NumActiveAtoms = GetNumAtoms() - NumSIMOMMAtoms;
				NumModes = (NumActiveAtoms)*3;
			}
			Vibs = std::make_unique<VibRec>(NumModes, GetNumAtoms());
			VibRec * lVibs = Vibs.get();

			//insufficient memory available to store the normal modes, so abort reading them in...
			// should alert the user to the reason he didn't get normal modes...
			//		if (!lVibs) {
			//			break;
			//		}
			long	imode=0, ifreq, LastPass=0, test, cmode;
			int		nchar;
			char	LineText[kMaxLineLength], token[kMaxLineLength];
			//Longest token that still leaves room for the 'i' appended to imaginary frequencies and the NUL
			static_assert(kMaxLineLength == 256, "update the field width of the %s conversions below");
			while (imode<NumModes) {
				if (!Buffer->LocateKeyWord("FREQUENCY:", 10)) break;
				long NumVibs = std::min(9L, NumModes-imode);
		//		long NumVibs = ((9) > (NumModes-imode)) ? (NumModes-imode) : (9);
				Buffer->GetLine(LineText);
				long LinePos = 11;
				long LineLength = strlen(LineText);
				for (long icol=0; icol<NumVibs; icol++) {
					if (LinePos<LineLength) {
						token[0]='\0';
						nchar = 0;
						int iscan = sscanf(&(LineText[LinePos]), "%254s%n", token, &nchar);
						LinePos += nchar;
						long tokenlength = strlen(token);
						if ((iscan>0)&&(nchar>0)&&(tokenlength>0)) {
							if ((LinePos + 1 < LineLength) && (LineText[LinePos + 1] == 'I')) {
								token[tokenlength] = 'i';
								tokenlength++;
								token[tokenlength]=0;
							}
							lVibs->Frequencies.push_back(std::string(token));
							LinePos+=2;
						} else NumVibs = icol;
					} else NumVibs = icol;
				}
				imode += NumVibs;
				//RAMAN type of runs now allow a symmetry
				if (Buffer->LocateKeyWord("SYMMETRY:", 9, Buffer->GetFilePos()+132)) {
					Buffer->GetLine(LineText);
					LinePos = 10;
					if ((imode == NumVibs)&&(lVibs->Symmetry.empty())) {
						lVibs->Symmetry.reserve(NumModes);
					}
					long LineLength2 = strlen(LineText);
					for (long icol=0; icol<NumVibs; icol++) {
						if (LinePos<LineLength2) {
							token[0]='\0';
							nchar = 0;
							int iscan = sscanf(&(LineText[LinePos]), "%254s%n", token, &nchar);
							LinePos += nchar;
							long tokenLen = strlen(token);
							if ((iscan>0)&&(nchar>0)&&(tokenLen>0)) {
								lVibs->Symmetry.push_back(std::string(token));
							} else NumVibs = icol;
						} else NumVibs = icol;
					}
				}
				if (Buffer->LocateKeyWord("REDUCED MASS:", 13, Buffer->GetFilePos()+132)) {
					Buffer->GetLine(LineText);
					LinePos = 14;
					if ((imode == NumVibs)&&(lVibs->ReducedMass.empty())) {
						lVibs->ReducedMass.reserve(NumModes);
					}
					LineLength = strlen(LineText);
					long	tVib = NumVibs;
					float	rmass;
					for (long icol=0; icol<tVib; icol++) {
						if (LinePos<LineLength) {
							test = sscanf(&(LineText[LinePos]), "%255s%n", token, &nchar);
							LinePos += nchar;
							if (test) {
								if (token[0] != '*') {
									test = sscanf(token, "%f", &rmass);
									if (test)
										lVibs->ReducedMass.push_back(rmass);
								} else lVibs->ReducedMass.push_back(10000.0);
							} else tVib = icol;
						} else tVib = icol;
					}
				}
				if (Buffer->LocateKeyWord("INTENSITY:", 10, Buffer->GetFilePos()+132)) {
					Buffer->GetLine(LineText);
					LinePos = 11;
					LineLength = strlen(LineText);
					long	tVib = NumVibs;
					float	Inten;
					for (long icol=0; icol<tVib; icol++) {
						if (LinePos<LineLength) {
							test = sscanf(&(LineText[LinePos]), "%255s%n", token, &nchar);
							LinePos += nchar;
							if (test) {
								if (token[0] != '*') {
									test = sscanf(token, "%f", &Inten);
									if (test)
										lVibs->Intensities[icol+LastPass] = Inten;
								} else lVibs->Intensities[icol+LastPass] = 10000.0;
							} else tVib = icol;
						} else tVib = icol;
					}
				}
				//In the 2010 version Mike is changing Raman intensity to Raman Activity
				if ((Buffer->LocateKeyWord("RAMAN INTENSITY:", 16, Buffer->GetFilePos()+132))||
					(Buffer->LocateKeyWord("RAMAN ACTIVITY:", 15, Buffer->GetFilePos()+132))) {
					Buffer->GetLine(LineText);
					LinePos = 17;
					if ((imode == NumVibs)&&(lVibs->RamanIntensity.empty())) {
						lVibs->RamanIntensity.reserve(NumModes);
					}
					LineLength = strlen(LineText);
					long	tVib = NumVibs;
					float	raman;
					for (long icol=0; icol<tVib; icol++) {
						if (LinePos<LineLength) {
							test = sscanf(&(LineText[LinePos]), "%255s%n", token, &nchar);
							LinePos += nchar;
							if (test) {
								if (token[0] != '*') {
									test = sscanf(token, "%f", &raman);
									if (test)
										lVibs->RamanIntensity.push_back(raman);
								} else lVibs->RamanIntensity.push_back(10000.0);
							} else tVib = icol;
						} else tVib = icol;
					}
				}
				if (Buffer->LocateKeyWord("DEPOLARIZATION:", 15, Buffer->GetFilePos()+132)) {
					Buffer->GetLine(LineText);
					LinePos = 16;
					if ((imode == NumVibs)&&(lVibs->Depolarization.empty())) {
						lVibs->Depolarization.reserve(NumModes);
					}
					LineLength = strlen(LineText);
					long	tVib = NumVibs;
					float	depol;
					for (long icol=0; icol<tVib; icol++) {
						if (LinePos<LineLength) {
							test = sscanf(&(LineText[LinePos]), "%255s%n", token, &nchar);
							LinePos += nchar;
							if (test) {
								if (token[0] != '*') {
									test = sscanf(token, "%f", &depol);
									if (test)
										lVibs->Depolarization.push_back(depol);
								} else lVibs->Depolarization.push_back(10000.0);
							} else tVib = icol;
						} else tVib = icol;
					}
				}
				test = Buffer->FindBlankLine();
				Buffer->SetFilePos(test);
				Buffer->SkipnLines(1);

				for (test=NumSIMOMMAtoms; test<GetNumAtoms(); test++) {
					if (!ProgressInd->UpdateProgress((100*Buffer->GetFilePos())/Buffer->GetFileLength()))
						{throw UserCancel();}

					Buffer->GetLine(LineText);
					LinePos = 20;
					float lmass = Prefs->GetSqrtAtomMass(Atoms[test].GetType()-1);
					for (ifreq=LastPass; ifreq<imode; ifreq++) {
						cmode = test + ifreq*GetNumAtoms();
						int iscan = sscanf(&(LineText[LinePos]), "%f%n", &((lVibs->NormMode[cmode]).x), &nchar);
						if (iscan <= 0) throw DataError();
						LinePos += nchar;
						(lVibs->NormMode[cmode]).x *= lmass;
					}
					Buffer->GetLine(LineText);
					LinePos = 20;
					for (ifreq=LastPass; ifreq<imode; ifreq++) {
						cmode = test + ifreq*GetNumAtoms();
						int iscan = sscanf(&(LineText[LinePos]), "%f%n", &((lVibs->NormMode[cmode]).y), &nchar);
						if (iscan <= 0) throw DataError();
						LinePos += nchar;
						(lVibs->NormMode[cmode]).y *= lmass;
					}
					Buffer->GetLine(LineText);
					LinePos = 20;
					for (ifreq=LastPass; ifreq<imode; ifreq++) {
						cmode = test + ifreq*GetNumAtoms();
						int iscan = sscanf(&(LineText[LinePos]), "%f%n", &((lVibs->NormMode[cmode]).z), &nchar);
						if (iscan <= 0) throw DataError();
						LinePos += nchar;
						(lVibs->NormMode[cmode]).z *= lmass;
					}
				}
			//ok apparently its the simomm atoms that are missing...
		//		if (NumSIMOMMAtoms > 0) { //zero out remaining atoms for SIMOMM runs
		//			for (int i=NumSIMOMMAtoms; i<GetNumAtoms(); i++) {
		//				cmode = i+ifreq*GetNumAtoms();
		//				(lVibs->NormMode[cmode]).x = 0.0;
		//				(lVibs->NormMode[cmode]).y = 0.0;
		//				(lVibs->NormMode[cmode]).z = 0.0;
		//			}
		//		}
				LastPass = imode;
				ProgressInd->ChangeText(mmp::Format("Read in %ld normal modes", LastPass).c_str());
				if (!ProgressInd->UpdateProgress((100*Buffer->GetFilePos())/Buffer->GetFileLength()))
					{throw UserCancel();}
			}
			lVibs->NumModes = LastPass;
		}
	} //trap errors here and discard the VibRec
	catch (const std::bad_alloc &) { //Memory error, cleanup and return.
		Vibs.reset();
		MessageAlert("Insufficient memory to read normal modes. Normal Modes will be skipped!");
	} catch (UserCancel) { //We need to rethrow this one since the whole operation should be aborted
		Vibs.reset();
		throw;
	} catch (...) { //File and data errors. Either way delete the vectors and return.
		MMP_LOG_CAUGHT("reading the normal modes");
		Vibs.reset();
		MessageAlert("Error parsing normal modes. Normal modes will be skipped.");
	}
}
//Parse Raman intensities from TDHF extended output ala exam39
void Frame::ParseTDHFXRaman(BufferFile * Buffer, Progress * ProgressInd) {
	if (!Vibs) return;
	if (Buffer->LocateKeyWord("RAMAN INTENSITY AT OMEGA", 24)) {
		ProgressInd->ChangeText("Parsing TDHF Raman Intensities");
		long NumModes = 6; //assume zeroes for trans/rotation modes
		for (int i=0; i<6; i++) Vibs->RamanIntensity.push_back(0.0);
		Buffer->SkipnLines(6);
		// Parsing lines of the form:
//		Freq  |Mult|  Intensity     (%)  |l-depol ratio|n-depol ratio
// 	   	[cm^-1]|    |                     |             |
		float	freq, mult, intensity;
		while (NumModes<Vibs->NumModes) {
			char LineText[kMaxLineLength];
			Buffer->GetLine(LineText);
			int c = sscanf(LineText, "%f|%f|%f", &freq, &mult, &intensity);
			if (c == 3) {
				intensity /= mult;
				for (int i=0; i<mult; i++) Vibs->RamanIntensity.push_back(intensity);
				NumModes += mult;
			} else {
				MessageAlert("Error parsing raman intensities. Aborting parsing of Raman information.");
				return;
			}
		}
	}
}
void Frame::ParseMolDenFrequencies(BufferFile * Buffer, WinPrefs * Prefs) {
	try {//catch errors locally
		if (Buffer->LocateKeyWord("[FREQ]", 6)) {
			Buffer->SkipnLines(1);
			long NumModes = 3*GetNumAtoms();
			Vibs = std::make_unique<VibRec>(NumModes, GetNumAtoms());
			VibRec * lVibs = Vibs.get();

			char	LineText[kMaxLineLength], token[kMaxLineLength];
			for (int i=0; i<NumModes; i++) {
				Buffer->GetLine(LineText);
				if (LineText[0] == '[') {
					NumModes = i;
					break;
				}
				int c =	sscanf(LineText, "%s", token);
				if (c == 1) {
					lVibs->Frequencies.push_back(std::string(token));
				} else {
					NumModes = i;
					break;
				}
				if (Buffer->GetFilePos() >= Buffer->GetFileSize()) {
					NumModes = i;
					break;
				}
			}
			Buffer->SetFilePos(0);
			if (Buffer->LocateKeyWord("[INT]", 5)) {
				Buffer->SkipnLines(1);
				char token2[kMaxLineLength];
				for (int i=0; i<NumModes; i++) {
					Buffer->GetLine(LineText);
					if (LineText[0] == '[') break;
					int c =	sscanf(LineText, "%s %s", token, token2);
					float inten;
					if (c >= 1) {
						int check = sscanf(token, "%f", &inten);
						if (check != 1) inten = 10000.0;
						lVibs->Intensities[i] = inten;
						if (c == 2) {
							check = sscanf(token, "%f", &inten);
							if (check != 1) inten = 10000.0;
							lVibs->RamanIntensity.push_back(inten);
						}
					} else break;
					if (Buffer->GetFilePos() >= Buffer->GetFileSize()) break;
				}
			}
			Buffer->SetFilePos(0);
			if (Buffer->LocateKeyWord("[FR-NORM-COORD]", 14)) {
				Buffer->SkipnLines(1);
				for (int i=0; i<NumModes; i++) {
					Buffer->GetLine(LineText);
					int check;
					if ((sscanf(LineText, "%s %d", token, &check) != 2) || (check != (i + 1))) {
						NumModes = i;
						break;
					}
					for (int j=0; j<GetNumAtoms(); j++) {
						Buffer->GetLine(LineText);
						long imode = j + i*GetNumAtoms();
						check = sscanf(LineText, "%f %f %f", &(lVibs->NormMode[imode].x), &(lVibs->NormMode[imode].y),
									   &(lVibs->NormMode[imode].z));
						float lmass = Prefs->GetSqrtAtomMass(Atoms[j].GetType()-1);
						lVibs->NormMode[imode] *= lmass;
					}
				}
			}
			lVibs->NumModes = NumModes;
		}
	} //trap errors here and discard the VibRec
	catch (const std::bad_alloc &) { //Memory error, cleanup and return.
		Vibs.reset();
		MessageAlert("Insufficient memory to read normal modes. Normal Modes will be skipped!");
	} catch (...) { //File and data errors. Either way delete the vectors and return.
		MMP_LOG_CAUGHT("reading the MolDen normal modes");
		Vibs.reset();
		MessageAlert("Error parsing normal modes. Normal modes will be skipped.");
	}
}
