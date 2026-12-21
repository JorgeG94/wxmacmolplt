/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Molekel (.mkl) file reader.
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

#if defined(WIN32)
#undef AddAtom
#endif


/**
  * Adds support for opening the MKL file extension. 
  * @param Buffer A BufferFileObject which the .MKL file is buffered into
  * to make parsing the file easier.  See the BufferFile object for valid
  * BufferFile operations.
  * @return Returns 1 upon open success or 0 on error or failure to open
*/
long FileReader::OpenMKLFile(BufferFile * Buffer){
	// buffer line for text to be scanned while parsing
	char Line[kMaxLineLength];
	// number of atomes in the structure described by this file
	long nAtoms = 0;
	// Placeholders for traversing file sections in Buffer
	FileOffset startOfSection = 0;
	FileOffset endOfSection = -1;
	// counters for line-by-line text input:
	// # of tokens sucessfully read in a sscanf call, # bytes total in line, 
	// current position in line, and the # of bytes read through one sscanf call
	int scanCount, bytesConsumed;
	long lineBytes, bytesRead;
	// flags to indicate $KEYWORD section completion and order-of-dependency
	// following.  Also used to enforce data parsing in-order (doesn't guarantee
	// that the file's data was in-order, only that it is parsed in-order)
	bool BasisDone = false, CoefAlphaDone = false, CoefBetaDone = false;
	bool OccAlphaDone = false, OccBetaDone = false;
	
	ProgressInd->ChangeText("Reading MKL file...");
	Frame * lFrame = MainData->cFrame;
	// first scan the file to determine the number of atoms
	//look throughout the file for the $COORD or the last $$
	//and count the number of lines between the two keywords 
	//(each line is another atom in the molecule)
	while (Buffer->GetFilePos() < Buffer->GetFileLength() 
			&& Buffer->LocateKeyWord("$COORD", 6)) {
		Buffer->SkipnLines(1); // skip $COORD line
		startOfSection = Buffer->GetFilePos();
		if (Buffer->LocateKeyWord("$END", 4)) {
			endOfSection = Buffer->GetFilePos();
			Buffer->SetFilePos(startOfSection);
		} else endOfSection = Buffer->GetFileSize();
		while (Buffer->GetFilePos() < endOfSection) {
			FileOffset startOfFramePos = Buffer->GetFilePos();
			FileOffset endOfFramePos = endOfSection;
			//individual geometries are separated by the "$$" line
			if (Buffer->LocateKeyWord("$$", 2, endOfSection)) {
				endOfFramePos = Buffer->GetFilePos();
				Buffer->SetFilePos(startOfFramePos);
			}
			nAtoms = (long) Buffer->GetNumLines(endOfFramePos);
			if (lFrame->GetNumAtoms()>0)
				lFrame = MainData->AddFrame(nAtoms, 0);
			for (long i=0; i<nAtoms; ++i) {
				CPoint3D Pos;
				int AtomType;
				if (Buffer->GetFilePos() >= endOfFramePos) {
					nAtoms = i;
					break;
				}
				Buffer->GetLine(Line);
				//parse line for atom type and x,y,z positions
				scanCount = sscanf(Line,"%d %f %f %f",&AtomType,&Pos.x,&Pos.y,&Pos.z);
				if (scanCount == 0) {
					nAtoms = i;
					break;
				}
				if (scanCount != 4) {
					MessageAlert("Error while reading coordinates.");
					return 0;
				}
				//add atom to the molecule
				lFrame->AddAtom(AtomType, Pos);
			}
			if (Buffer->GetFilePos() < endOfSection) Buffer->SkipnLines(1);
			//setup bonds, if needed
			if (Prefs->GetAutoBond() && (nAtoms > 0))
				lFrame->SetBonds(Prefs, false, ProgressInd);
		}
	} // Coords done

	// now look for Basis data
	if ((0<lFrame->GetNumAtoms())&&(Buffer->LocateKeyWord("$BASIS", 6))) {
		bool error = false;
		// totals counters
		unsigned long nShells = 0, linesInBasis = 0;
		// other counters; may be set to -1 as a reset to offset an increment
		// thus placing back at 0 for a subsequent iteration
		long iShell = 0, iAtom = 0, shellsPeriAtom = 0;
		// temp vars for line-at-a-time read 
		long nFunc;	
		char IType[5];
		float Sc;
		Buffer->SkipnLines(1);
		startOfSection = Buffer->GetFilePos();
		
		// count total number of shells in Basis section by counting
		// the number of lines formatted according to the sscanf below
		while ((Buffer->GetFilePos()<Buffer->GetFileSize())) {
			Buffer->GetLine(Line);
			++linesInBasis;
			// continue until we find the end of the group / start of next
			if (FindKeyWord(Line, "$END", 4)<0 && FindKeyWord(Line, "$COEFF", 6)<0 
				&& FindKeyWord(Line, "$OCC", 4)<0) {
				lineBytes = strlen(Line);
				bytesRead = 0;
				while (bytesRead < lineBytes) {
					scanCount = sscanf(&(Line[bytesRead]), 	"%ld %4[lLsSpPdDfF] %f%n",
								&nFunc, IType, &Sc, &bytesConsumed);
					if (scanCount == 3) { 
						bytesRead+=bytesConsumed;
						++nShells;
					} else
						break;
				}
			}
			else // end of group has been determined
				break;
		}

		// Now that shells are counted, we can create the BasisSet and parse data
		MainData->Basis = new BasisSet(nAtoms, nShells);
		if (MainData->Basis == NULL) error = true;
		
		// go back to the line right after $BASIS so we can parse the data
		Buffer->SetFilePos(startOfSection);
		// reiterate through Basis section to get and save BasisSet data
		while (iShell < nShells && iAtom < nAtoms && !error) {
			Buffer->GetLine(Line);
			
			// we only use IType read; nFunc is redundant; Sc(ale Factor) we don't use
			scanCount = sscanf(Line, "%ld %4[lLsSpPdDfF] %f%n",
								&nFunc, IType, &Sc, &bytesConsumed);
			if (3==scanCount) {
				// create this BasisShell in the BasisSet
				MainData->Basis->Shells.push_back(BasisShell());	
				// increment the shell count in the BasisSet (how many shells parsed)
				MainData->Basis->NumShells++; 
				// cast "SP" to L for simplicity
				if ('S'==toupper(IType[0]) && 'P'==toupper(IType[1])) {
					IType[0] = 'L';
					IType[1] = '\0';
				}
				// save the type of this BasisShell
				switch (toupper(IType[0])) {
					case 'L':
						MainData->Basis->Shells[iShell].ShellType = LShell;
						break;
					case 'S':
						MainData->Basis->Shells[iShell].ShellType = SShell;
						break;
					case 'P':
						MainData->Basis->Shells[iShell].ShellType = PShell;
						break;
					case 'D':
						MainData->Basis->Shells[iShell].ShellType = DShell;
						break;
					case 'F':
						MainData->Basis->Shells[iShell].ShellType = FShell;
						break;
				}
				// add first shell of this atom to BasisMap and save NuclearCharge
				if (0==shellsPeriAtom) {
					MainData->Basis->BasisMap[2*iAtom]=iShell;
					MainData->Basis->NuclearCharge[iAtom] = (long)(lFrame->GetAtomType(iAtom));
				}
				MainData->Basis->NumFuncs += MainData->Basis->Shells[iShell].GetNumFuncs(false);
				// read in functions for this shell (kinda dumb: grab rows of floats if
				// the line isn't formatted like the lines we grab ITypes from)
				char tmpStr[5];
				float tmpFloat[3];
				bool stopReadingShell = false;
				while ( !stopReadingShell ) {
					Buffer->GetLine(Line);
					if (3==sscanf(Line, "%ld %4[lLsSpPdDfF] %f", &nFunc, IType, &Sc)) {
						Buffer->BackupnLines(1);
						break;
					}
					scanCount = sscanf(Line, "%f %f %f", &tmpFloat[0], &tmpFloat[1], &tmpFloat[2]);
					// non-SP (L) case: one exponent, one coef per line
					if (2==scanCount && LShell!=MainData->Basis->Shells[iShell].ShellType) {
						MainData->Basis->Shells[iShell].NumPrims++;
						MainData->Basis->Shells[iShell].Exponent.push_back(tmpFloat[0]);
						MainData->Basis->Shells[iShell].NormCoef.push_back(tmpFloat[1]);
					}
					// SP (L) case: one exp, two coeff's per line
					else if (3==scanCount && LShell==MainData->Basis->Shells[iShell].ShellType) {
						MainData->Basis->Shells[iShell].NumPrims++;
						MainData->Basis->Shells[iShell].Exponent.push_back(tmpFloat[0]);
						MainData->Basis->Shells[iShell].NormCoef.push_back(tmpFloat[1]);
						MainData->Basis->Shells[iShell].NormCoef.push_back(tmpFloat[2]);
					} 
					// We've found the end of this Atom's Basis Set, end of the $BASIS section
					// or else we've hit an error
					else if (1==sscanf(Line, "%4s%n", tmpStr, &bytesConsumed)) {
						if (2==bytesConsumed && 0==strncmp(tmpStr, "$$", 3)) { 
							// add ending shell of this atom to BasisMap
							MainData->Basis->BasisMap[2*iAtom+1]=iShell;
							// we'll move on to next atom (or be done with Basis)
							++iAtom;
							shellsPeriAtom = -1;	// reset for next atom;
							stopReadingShell = true;
							break;
						}
						else if (4==bytesConsumed && 0==strncmp(tmpStr, "$END", 5)) {
							// same as above, but need to break out of basis parsing
							MainData->Basis->BasisMap[2*iAtom+1]=iShell;
							++iAtom;
							stopReadingShell = true;
							// BasisDone = true;
							// possibly needed when trying to make parser more intelligent when the 
							// file isn't formatted perfectly; eg, there is a blank line after $END
							break;
						}
						else {
							error = true;
						}
					} else { // likely hit a blank line
						MainData->Basis->BasisMap[2*iAtom+1]=iShell;
						++iAtom;
						stopReadingShell = true;
					}
				}
				// move on to next shell in next iteration
				++iShell;
				++shellsPeriAtom;
			}
			else if (FindKeyWord(Line, "$END", 4) >-1) {
				BasisDone = true;
				break;
			}
			else {
				error = true;
				break;
			}

		} // creating BasisSet
		if (error && !BasisDone) {
			// Free what we have and set it NULL so dependent functions won't crash
			if (MainData->Basis != NULL) delete MainData->Basis;
			MainData->Basis = NULL;
			MessageAlert("Error while reading. No basis set created.");
		} else {
			BasisDone = true;
			MainData->Basis->NuclearChargesAreValid(true);
		}
	}
	// now look for Alpha Coefficients (Orbitals; depends on BasisSet)
	if (BasisDone&&(MainData->Basis != NULL)&&(Buffer->LocateKeyWord("$COEFF_ALPHA", 12))) {
		Buffer->GetLine(Line); // skip $COEFF_ALPHA line
		bool error = false;
		char tmpStr[5];
		// counters for within iterations and overall in this section
		unsigned long iSymCount, symCount = 0, eigenvecCount = 0;

		// we assume that the number of Basis Functions is the number
		// coefficients.  Otherwise we should throw an error
		long nOrbs = MainData->Basis->GetNumBasisFuncs(false);
		// create the OrbitalRec and save it if successful
		OrbitalRec *OrbSet = new OrbitalRec(nOrbs, nOrbs, nOrbs);
		if (OrbSet != NULL) lFrame->Orbs.push_back(OrbSet);

		// read the section until we hit the end.  should be modified to halt on EOF
		while ((Buffer->GetFilePos()<Buffer->GetFileSize())&&!error) {
			Buffer->GetLine(Line);
			// continue until we find the end of the group
			if (FindKeyWord(Line, "$", 1)<0 && 0!=strncmp(Line, "\0", kMaxLineLength)) {
				lineBytes = strlen(Line);
				bytesRead = 0;
				iSymCount = 0;
				
				// get the Alpha symmetry symbols a line at a time (should be 5 per line, 
				// except possibly the last block may have fewer per line)
				while (bytesRead < lineBytes) {
					scanCount = sscanf(&Line[bytesRead], "%s%n", tmpStr, &bytesConsumed);
					if (1==scanCount) {
						tmpStr[4] = '\0'; // SymType is 5 chars wide and must be null-terminated
						strncpy(&OrbSet->SymType[5*symCount], tmpStr, 4);
						bytesRead+=bytesConsumed;
						++iSymCount;
						++symCount;
					} else
						break;
				} // got sym line
				
				// next come Alpha eigenvectors (Energy; first row of data after syms)
				Buffer->GetLine(Line);
				lineBytes = strlen(Line);
				bytesRead = 0;
				float tmpEigenvec;
				// get a line of the values at a time (should be 5 per line, except possibly 
				// the last block may have fewer per line)
				while (bytesRead < lineBytes) {
					scanCount = sscanf(&Line[bytesRead], "%f%n", &tmpEigenvec, &bytesConsumed);
					if (scanCount == 1) {
						lFrame->Orbs[0]->Energy[eigenvecCount] = tmpEigenvec;
						bytesRead += bytesConsumed;
						++eigenvecCount;
					} else
						break;
				} //got eigenvector line

				// now get the Alpha coefficients
				for (long iLine=0; iLine < nOrbs; ++iLine) {
					Buffer->GetLine(Line);
					// each line should contain up to 5 orbitals
					lineBytes = strlen(Line);
					bytesRead = 0;
					long iCoef = 0;
					float tmpCoef;
					// get coefficients line at a time, "symCount" times
					while (bytesRead < lineBytes && iCoef < symCount) {
						scanCount = sscanf(&Line[bytesRead], "%f%n", &tmpCoef, &bytesConsumed);
						if (scanCount == 1) {
							OrbSet->Vectors[(symCount-iSymCount)*nOrbs+iCoef*nOrbs+iLine] = tmpCoef;
							bytesRead += bytesConsumed;
							++iCoef;
						} else
							break;
					}
					if (iCoef < iSymCount) error = true;
					if (error) break;
				} // got coefs block
				if (error) break;
			}
			else
				break; // found $END of $COEFF_ALPHA
		}
		if (error) {
			// free what we have and set NULL so dependent functions won't crash
			if (OrbSet != NULL) delete OrbSet;
			lFrame->Orbs[0] = NULL;
			MessageAlert("Error while reading. No orbital set created.");
		}
		else
			CoefAlphaDone = true;
	} // Alpha Coefficients (Orbitals) done

	// now look for Beta Coefficients (Orbitals; optional; depends on Alpha Coefficients)
	if (CoefAlphaDone&&(Buffer->LocateKeyWord("$COEFF_BETA", 11))) {
		Buffer->GetLine(Line); // skip $COEFF_BETA line
		bool error = false;
		char tmpStr[5];
		// counters for within iterations and overall in this section
		unsigned long iSymCount, symCount = 0, eigenvecCount = 0;
		// we assume that the number of Basis Functions is the number
		// coefficients.  Otherwise wei should throw an error
		long nOrbs = MainData->Basis->GetNumBasisFuncs(false);
	
		while ((Buffer->GetFilePos()<Buffer->GetFileSize())&&!error) {
			Buffer->GetLine(Line);
			// continue until we find the end of the group
			if (FindKeyWord(Line, "$", 1)<0 && 0!=strncmp(Line, "\0", kMaxLineLength)) {
				lineBytes = strlen(Line);
				bytesRead = 0;
				iSymCount = 0;
				
				// get the Beta symmetry symbols a line at a time (should be 5 per line, 
				// except possibly the last block may have fewer per line)
				while (bytesRead < lineBytes) {
					scanCount = sscanf(&Line[bytesRead], "%s%n", tmpStr, &bytesConsumed);
					if (1==scanCount) {
						tmpStr[4] = '\0'; // SymType is 5 chars wide and must be null-terminated
						strncpy(&lFrame->Orbs[0]->SymTypeB[5*symCount], tmpStr, 4);
						bytesRead+=bytesConsumed;
						++iSymCount;
						++symCount;
					} else
						break;
				} // get sym line
				
				// next come Beta eigenvectors (Energy; first row of data after syms)
				Buffer->GetLine(Line);
				lineBytes = strlen(Line);
				bytesRead = 0;
				float tmpEigenvec;
				// get a line of the values at a time (should be 5 per line, except possibly 
				// the last block may have fewer per line)
				while (bytesRead < lineBytes) {
					scanCount = sscanf(&Line[bytesRead], "%f%n", &tmpEigenvec, &bytesConsumed);
					if (scanCount == 1) {
						lFrame->Orbs[0]->EnergyB[eigenvecCount] = tmpEigenvec;
						bytesRead += bytesConsumed;
						++eigenvecCount;
					} else
						break;
				} //get eigenvector line

				// now get the Beta coefficients
				for (long iLine=0; iLine < nOrbs; ++iLine) {
					Buffer->GetLine(Line);
					// each line will contain up to 5 orbitals
					lineBytes = strlen(Line);
					bytesRead = 0;
					long iCoef = 0;
					float tmpCoef;
					// get coefficients line at a time, "symCount" times
					while (bytesRead < lineBytes && iCoef < symCount) {
						scanCount = sscanf(&Line[bytesRead], "%f%n", &tmpCoef, &bytesConsumed);
						if (scanCount == 1) {
							lFrame->Orbs[0]->VectorsB[(symCount-iSymCount)*nOrbs+iCoef*nOrbs+iLine] = tmpCoef;
							bytesRead += bytesConsumed;
							++iCoef;
						} else
							break;
					}
					if (iCoef < iSymCount) error = true;
					if (error) break;
				} // get coef block
				if (error) break;
			}
			else
				// if not found $END??
				break; // found $END of $COEFF_BETA
		}
		if (error) {
			// If we got to this point, Alpha was done correctly, so we don't delete the
			// OrbitalRec -just resize it to exclude Beta (check for NULL to be safe)
			if (lFrame->Orbs[0] != NULL) 
				lFrame->Orbs[0]->ReSize(MainData->Basis->GetNumBasisFuncs(false), 0);
			MessageAlert("Error while reading. No beta orbital set added.");
		}
		else
			CoefBetaDone = true;
	} // Beta Coefficients (orbitals) done
	else if (BasisDone && CoefAlphaDone) // no Beta Coeffs
		lFrame->Orbs[0]->ReSize(MainData->Basis->GetNumBasisFuncs(false), 0);

	// now look for Alpha Orbital Occupations (optional; depends on COEFF_ALPHA)
	if (CoefAlphaDone&&(Buffer->LocateKeyWord("$OCC_ALPHA", 10))) { 
		Buffer->SkipnLines(1); // skip $OCC_ALPHA line
		bool error = false;
		// the number of orbital occupations should be the number of basis functions
		long nOrbs = MainData->Basis->GetNumBasisFuncs(false);
		lFrame->Orbs[0]->OrbOccupation = new float[nOrbs];
		// if the array was allocated fine, we can continue
		if (lFrame->Orbs[0]->OrbOccupation != NULL) {
			// counters and a temporary slot for data read one item at a time
			long occCount = 0, lineOccs;
			float tmpOcc;
			// read the occupation numbers end $END; should have a case for EOF read
			while ((Buffer->GetFilePos()<Buffer->GetFileSize())&&!error) {
				Buffer->GetLine(Line);
				// continue until we find the end of the group
				if (FindKeyWord(Line, "$", 1)<0 && 0!=strncmp(Line, "\0", kMaxLineLength)) { 
					lineBytes = strlen(Line);
					bytesRead = 0;
					lineOccs = 0; 
					//read line at a time, up to 5, and within number of orb's defined above
					while (bytesRead < lineBytes && lineOccs < 5 && occCount < nOrbs) {
						scanCount = sscanf(&Line[bytesRead], "%f%n", &tmpOcc, &bytesConsumed);
						if (scanCount == 1) {
							bytesRead+=bytesConsumed;
							lFrame->Orbs[0]->OrbOccupation[occCount] = tmpOcc;
							++lineOccs;
							++occCount;
						} 
						else
							break;
					}
					if (error) break;
				}
				else
					break;
			}
			// insufficient data
			if (occCount < nOrbs) 
				error = true;
			// else set the number occupied to what we read.
			else 
				lFrame->Orbs[0]->NumOccupiedAlphaOrbs = occCount;		
		}
		if (error) {
			// free what we have and set NULL so dependent functions won't crash
			if (lFrame->Orbs[0]->OrbOccupation != NULL) 
				delete lFrame->Orbs[0]->OrbOccupation;
			lFrame->Orbs[0]->OrbOccupation = NULL;
			MessageAlert("Error while reading. No Alpha Occupations added.");
		}
		else
			OccAlphaDone = true;	
	}// Occ_Alpha done

	// now look for Beta Orbital Occupations (optional; depends on COEFF_BETA)
	if (CoefBetaDone&&OccAlphaDone&&(Buffer->LocateKeyWord("$OCC_BETA", 9))) { 
		Buffer->SkipnLines(1); // skip $OCC_BETA line
		bool error = false;

		lFrame->Orbs[0]->setOrbitalWavefunctionType(UHF);
		long nOrbs = MainData->Basis->GetNumBasisFuncs(false);
		lFrame->Orbs[0]->OrbOccupationB = new float[nOrbs];
		if (lFrame->Orbs[0]->OrbOccupationB != NULL) {
			// counters and a temporary slot for data read one item at a time
			long occCount = 0, lineOccs;
			float tmpOcc;
		
			while ((Buffer->GetFilePos()<Buffer->GetFileSize())&&!error) {
				Buffer->GetLine(Line);
				// continue until we find the end of the group
				if (FindKeyWord(Line, "$", 1)<0 && 0!=strncmp(Line, "\0", kMaxLineLength)) { 
					lineBytes = strlen(Line);
					bytesRead = 0;
					lineOccs = 0; 
					//read line at a time, up to 5, and within number of orb's defined above
					while (bytesRead < lineBytes && lineOccs < 5 && occCount < nOrbs) {
						scanCount = sscanf(&Line[bytesRead], "%f%n", &tmpOcc, &bytesConsumed);
						if (scanCount == 1) {
							bytesRead+=bytesConsumed;
							lFrame->Orbs[0]->OrbOccupationB[occCount] = tmpOcc;
							++lineOccs;
							++occCount;
						} 
						else
							break;
					}
					if (error) break;
				}
				else
					break;
			}
			// insufficient data
			if (occCount < nOrbs) 
				error = true;
			// else set the number occupied to what we read.
			else 
				lFrame->Orbs[0]->NumOccupiedBetaOrbs = occCount;		
		}
		if (error) {
			// free what we have and set NULL so dependent functions won't crash
			if (lFrame->Orbs[0]->OrbOccupationB != NULL)
				delete lFrame->Orbs[0]->OrbOccupationB;
			lFrame->Orbs[0]->OrbOccupationB = NULL; 
			MessageAlert("Error while reading. No Beta Occupations added.");
		}
		else
			OccBetaDone = true;		
	}// Occ_Beta Done

	// now look for vibrational frequencies for the last frame (independent)
	if ((0<lFrame->GetNumAtoms())&&(Buffer->LocateKeyWord("$FREQ", 5))) {
		Buffer->SkipnLines(1);	// skip $FREQ line
		// create the VibRec
		lFrame->Vibs = new VibRec(3*lFrame->NumAtoms, lFrame->NumAtoms);
		//continue only if we're successful
		if (lFrame->Vibs != NULL) {
			long nModes=0;
			char freq[kMaxLineLength];
			bool error = false;	//Use the error flag to bail out once we hit an error
			while ((Buffer->GetFilePos())<(Buffer->GetFileSize())&&!error) {
				Buffer->GetLine(Line);
				//continue until we find the end of the group
				if (FindKeyWord(Line, "$", 1)<0 && 0!=strncmp(Line, "\0", kMaxLineLength)) { 
					//the first line is the symmetry symbolis which we ignore
					// (we should've gotten those from the Alpha/Beta Coefficients)
					Buffer->GetLine(Line);	//next line is the frequencies
					long lineModes=0;
					lineBytes = strlen(Line);
					bytesRead = 0;
					// read Frequencies as strings one at a time in one line
					while (bytesRead < lineBytes) {
						scanCount = sscanf(&Line[bytesRead], "%s%n", freq, &bytesConsumed);
						if (scanCount == 1) {
							lFrame->Vibs->Frequencies.push_back(freq);
							bytesRead += bytesConsumed;
							++lineModes;
						} else
							break;
					}
					//Next come the vibrational offsets
					for (long iatm=0; iatm<lFrame->NumAtoms; ++iatm) {
						Buffer->GetLine(Line);
						//each line will normally contain x, y, z for one atom for 3 modes
						bytesRead = 0;
						for (long imode=0; imode<lineModes; ++imode) {
							CPoint3D temp;
							scanCount = sscanf(&Line[bytesRead], "%f %f %f%n",
												   &temp.x, &temp.y, &temp.z, &bytesConsumed);
							if (scanCount == 3) {
								lFrame->Vibs->NormMode[iatm + lFrame->NumAtoms*(nModes+imode)] = temp;
								bytesRead += bytesConsumed;
							} else {
								lineModes = imode;
								error = true;
								break;
							}
						}
						if (error) break;
					}
					nModes += lineModes;
				} else
					break;
			}// end while in file and not error
			lFrame->Vibs->NumModes = nModes;
			lFrame->Vibs->Resize(nModes);
		}
	} // vibrational frequencies done
	// Don't need an else, case, since lFrame->Vibs would be NULL, anyway
	// We don't handle the $DIPOLE section in MKL files
	// OpenMKLFile() can return "success" because we are done parsing the file
	return 1;
}

