/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	FrameOrbitals.cpp

	Frame methods that read orbital coefficient vectors (GAMESS log, Molden,
	MP2 data). Split out of Frame.cpp.
*/

#include <vector>
#include "Globals.h"
#include "GlobalExceptions.h"
#include "Log.h"
#include "MyTypes.h"
#include "myFiles.h"
#include "Frame.h"
#include "BasisSet.h"
#include "Progress.h"
#include "Prefs.h"
#include "Gradient.h"
#include "AtomTypeList.h"
#include "LineScan.h"
#include "SphericalToCartesian.h"
#include <string.h>
#include <new>
#include <ctype.h>
#include "MoleculeOwner.h"
#include <algorithm>

#if defined(WIN32)
#undef AddAtom
#endif


void ReadGAMESSlogVectors(BufferFile * Buffer, float *Vectors, long MaxFuncs, long NumFuncs);

void Frame::ParseGAMESSGuessVectors(BufferFile * Buffer, long NumFuncs, TypeOfWavefunction t,
									Progress * lProgress) {
	//first we need to parse off the separate list of occupancies, then try
	//using the normal eigenvector routine to parse the rest.
	//What is the UHF behavior? There are a couple of problems. First UHF needs to be handled
	//also ROHF printout seems broke since it prints alpha and beta orbitals separately
	//finally the MCSCF guess appears to have all zero occupation #'s.
	std::vector<float> Occupancies;	//zero-filled; empty when the file lists none
	char	Line[kMaxLineLength+1];
	long NumOrbs = NumFuncs;
	//occupancies are printed out when using HCORE or Huekel guess types
	if (Buffer->LocateKeyWord("ASSIGNED OCCUPANCIES", 20)) {
		Buffer->SkipnLines(2);
		Occupancies.assign(static_cast<size_t>(NumFuncs), 0.0f);
		int iorb = 0;
		while (iorb < NumOrbs) {
			long imaxorb = std::min(10L, NumOrbs-iorb);	//Max of 10 orbitals per line
			Buffer->GetLine(Line);
			int LinePos = 0;
			for (int jorb=0; jorb<imaxorb; jorb++) {
				int nChar;
				int ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(Occupancies[iorb]), &nChar);
				if (ScanErr==1) LinePos += nChar;
				else {
					imaxorb = jorb;
					if (jorb==0) {	//No more orbitals found
						imaxorb = 0;
						NumOrbs = iorb;
					}
					break;
				}
				iorb++;
			}
			if (imaxorb <= 0) break;
		}
		NumOrbs = iorb;
	}
	Buffer->BackupnLines(1);
	Buffer->SetFilePos(Buffer->FindBlankLine());
	Buffer->SkipnLines(1);
	if (NumOrbs > 0) {
		OrbitalRec * orbs = ParseGAMESSEigenVectors(Buffer, NumFuncs, NumOrbs,
								/*long NumBetaOrbs*/ 0, NumOrbs, 0,
								t, lProgress);
		if (orbs) {
			//SetOccupancy copies the values
			if (!Occupancies.empty()) orbs->SetOccupancy(Occupancies.data(), NumFuncs);
			orbs->setOrbitalType(TypeOfOrbital::GuessOrbital);
		}
	}
}
/// Reads one GAMESS symmetry label (at most 4 characters) at text and returns what sscanf returns.
static int ScanSymLabel(const char * text, std::string & label, int & nChar) {
	char field[5] = "";
	const int result = sscanf(text, "%4s%n", field, &nChar);
	if (result > 0) label = field;
	return result;
}
//Handle MCSCF vectors (Natural and Optimized)
void Frame::ParseGAMESSMCSCFVectors(BufferFile * Buffer, long NumFuncs,
		long NumOrbs, Progress * lProgress) {
	long	iorb, imaxorb=0, NumNOrbs=0, NumOptOrbs=0, TestOrb,
			ScanErr, LinePos, jorb;
	int		nChar;
	float	*Vectors, *lEnergy, *OccNums;
	std::string * SymType;
	char Line[kMaxLineLength + 1];

	long StartPos = Buffer->GetFilePos(), NOrbPos = StartPos, OptOrbPos = StartPos;
		//Look for the MCSCF Natural Orbitals, really should only read them in
		//for FORS type MCSCF functions
	if (Buffer->LocateKeyWord("MCSCF NATURAL ORBITALS", 22)) {
		NOrbPos = Buffer->GetFilePos();
		imaxorb =1;
		NumNOrbs = NumOrbs;
	} else if (Buffer->LocateKeyWord("-MCHF- NATURAL ORBITALS", 23)) {
		NOrbPos = Buffer->GetFilePos();
		imaxorb =1;
		NumNOrbs = NumOrbs;
	}
	Buffer->SetFilePos(StartPos);
	if (Buffer->LocateKeyWord("MCSCF OPTIMIZED ORBITALS", 24)) {
		OptOrbPos = Buffer->GetFilePos();
		imaxorb++;
		NumOptOrbs = NumFuncs;	//GAMESS now seems to print all optimized orbs
	} else if (Buffer->LocateKeyWord("-MCHF- OPTIMIZED ORBITALS", 25)) {
		OptOrbPos = Buffer->GetFilePos();
		imaxorb++;
		NumOptOrbs = NumFuncs;	//GAMESS now seems to print all optimized orbs
	}
	Buffer->SetFilePos(StartPos);
	if (imaxorb==0) return;	//No MC orbital vectors found

	long maxfuncs = NumFuncs;	//Always true
	std::unique_ptr<OrbitalRec> OrbSet;

	try {
		if (NumNOrbs) {	//read in the Natural Orbitals
			OrbSet = std::make_unique<OrbitalRec>(NumNOrbs, 0, maxfuncs);
			OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::MCSCF);
			OrbSet->setOrbitalType(TypeOfOrbital::NaturalOrbital);
			Vectors = DataOrNull(OrbSet->Vectors);
			lEnergy = DataOrNull(OrbSet->Energy);
			SymType = DataOrNull(OrbSet->SymType);
			bool SymmetriesFound = true;
			OrbSet->OrbOccupation.assign(NumNOrbs, 0.0f);
			OccNums = DataOrNull(OrbSet->OrbOccupation);
				//Clear the occupation numbers just in case a full set is not read in
			for (iorb=0; iorb<NumNOrbs; iorb++) OccNums[iorb] = 0.0;

			Buffer->SetFilePos(NOrbPos);
			Buffer->SkipnLines(3);
			iorb=0;
			while (iorb<NumNOrbs) {
					// Allow a little backgrounding and user cancels
					if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
						return;
					}
				imaxorb = ((10) > (NumNOrbs-iorb)) ? (NumNOrbs-iorb) : (10);	//Max of 10 orbitals per line
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {
					ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
					if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
					else {
						imaxorb = jorb;
						if (jorb==0) {	//No more orbitals found
							imaxorb = 0;
							NumNOrbs = iorb;
						}
						break;
					}
				}
				if (imaxorb <= 0) break;
				Buffer->GetLine(Line);
					//Older versions had a blank line, skip it if present
				if (IsBlank(Line)) Buffer->GetLine(Line);	
					//first read in the orbital energy/occupation number of each orbital
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital energies
					ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(lEnergy[iorb+jorb]),&nChar);
					if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
					if (lEnergy[iorb+jorb] >= 0.0) {	//Only core orbital energies are printed
						if (OccNums) OccNums[iorb+jorb] = lEnergy[iorb+jorb];
						lEnergy[iorb+jorb] = 0.0;
					} else if (OccNums) OccNums[iorb+jorb] = 2.0;
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
				//In old versions orbital symetries are not printed for Natural orbitals, but new versions have them
				Buffer->GetLine(Line);
				if (!IsBlank(Line)) {
					LinePos = 0;
					for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
						ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
						if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
						LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
					}
				} else SymmetriesFound = false;
					//read in the vector block
				ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*maxfuncs]), maxfuncs, imaxorb);
				iorb += imaxorb;
				Buffer->SkipnLines(1);	//Skip blank line between blocks
			}
			if (!SymmetriesFound) {
				OrbSet->SymType = {};
			}			
			OrbSet->ReSize(NumNOrbs, 0);
		}
	}
	catch (...) {
		MMP_LOG_CAUGHT("reading the MCSCF natural orbitals");
		OrbSet.reset();
	}
	if (OrbSet) {
		OrbSet->SetOrbitalOccupancy(NumNOrbs, 0);	//We should know the occupation # for all natural orbs.
		AddOrbitalSet(std::move(OrbSet));
	}
	try {
		if (NumOptOrbs) {
			OrbSet = std::make_unique<OrbitalRec>(NumOptOrbs, 0, maxfuncs);
			Vectors = DataOrNull(OrbSet->Vectors);
			lEnergy = DataOrNull(OrbSet->Energy);
			SymType = DataOrNull(OrbSet->SymType);
			OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::MCSCF);
			OrbSet->setOrbitalType(TypeOfOrbital::OptimizedOrbital);

			Buffer->SetFilePos(OptOrbPos);	//move to the pre-determined start of the optimized orbitals
			Buffer->SkipnLines(3);
			iorb=0;
			while (iorb<NumOptOrbs) {
					// Allow a little backgrounding and user cancels
					if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
						return;
					}
	//			imaxorb = std::min(10L, NumOptOrbs-iorb);	//Max of 10 orbitals per line
				imaxorb = ((10) > (NumOptOrbs-iorb)) ? (NumOptOrbs-iorb) : (10);	//Max of 10 orbitals per line
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {
					ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
					if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
					else {
						imaxorb = jorb;
						if (jorb==0) {	//No more orbitals found
							imaxorb = 0;
							NumOptOrbs = iorb;
						}
						break;
					}
				}
				if (imaxorb <= 0) break;
					//first read in the orbital energy/occupation number of each orbital
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital energies
					ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(lEnergy[iorb+jorb]),&nChar);
					if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
					ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
					if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
					//read in the vector block
				ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*maxfuncs]), maxfuncs, imaxorb);
				iorb += imaxorb;
				Buffer->SkipnLines(1);	//Skip blank line between blocks
			}
			OrbSet->ReSize(NumOptOrbs, 0);
		}
	}
	catch (...) {
		MMP_LOG_CAUGHT("reading the MCSCF optimized orbitals");
		OrbSet.reset();
	}
	if (OrbSet) {
		AddOrbitalSet(std::move(OrbSet));
	}
}
//There is a relatively rare runtype based on MCSCF that produces diabatic orbitals
//Mike describes these as neither the final MOs or Naturals orbitals (though there are occupancies)
void Frame::ParseGAMESSMCSCFDiabaticVectors(BufferFile * Buffer, long NumFuncs,
									long NumOrbs, Progress * lProgress) {
	long	iorb, imaxorb=0, NumNOrbs=0, TestOrb,
	ScanErr, LinePos, jorb;
	int		nChar;
	float	*Vectors, *lEnergy, *OccNums;
	std::string * SymType;
	char Line[kMaxLineLength + 1];

	long maxfuncs = NumFuncs;	//Always true
	std::unique_ptr<OrbitalRec> OrbSet;
	NumNOrbs = NumOrbs;
	
	try {
		OrbSet = std::make_unique<OrbitalRec>(NumNOrbs, 0, maxfuncs);
		OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::MCSCF);
		OrbSet->setOrbitalType(TypeOfOrbital::DiabaticMolecularOrbital);
		Vectors = DataOrNull(OrbSet->Vectors);
		lEnergy = DataOrNull(OrbSet->Energy);
		SymType = DataOrNull(OrbSet->SymType);
		bool SymmetriesFound = true;
		OrbSet->OrbOccupation.assign(NumNOrbs, 0.0f);
		OccNums = DataOrNull(OrbSet->OrbOccupation);
		//Clear the occupation numbers just in case a full set is not read in
		for (iorb=0; iorb<NumNOrbs; iorb++) OccNums[iorb] = 0.0;
		
		Buffer->SetFilePos(Buffer->FindBlankLine());
		Buffer->SkipnLines(1);
		iorb=0;
		while (iorb<NumNOrbs) {
			// Allow a little backgrounding and user cancels
			if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
				return;
			}
			imaxorb = ((10) > (NumNOrbs-iorb)) ? (NumNOrbs-iorb) : (10);	//Max of 10 orbitals per line
			Buffer->GetLine(Line);
			LinePos = 0;
			for (jorb=0; jorb<imaxorb; jorb++) {
				ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
				if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
				else {
					imaxorb = jorb;
					if (jorb==0) {	//No more orbitals found
						imaxorb = 0;
						NumNOrbs = iorb;
					}
					break;
				}
			}
			if (imaxorb <= 0) break;
			Buffer->GetLine(Line);
			//Older versions had a blank line, skip it if present
			if (IsBlank(Line)) Buffer->GetLine(Line);	
			//first read in the orbital energy/occupation number of each orbital
			LinePos = 0;
			for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital energies
				ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(lEnergy[iorb+jorb]),&nChar);
				if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
				if (lEnergy[iorb+jorb] >= 0.0) {	//Only core orbital energies are printed
					if (OccNums) OccNums[iorb+jorb] = lEnergy[iorb+jorb];
					lEnergy[iorb+jorb] = 0.0;
				} else if (OccNums) OccNums[iorb+jorb] = 2.0;
				LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
			}
			//In old versions orbital symetries are not printed for Natural orbitals, but new versions have them
			Buffer->GetLine(Line);
			if (!IsBlank(Line)) {
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
					ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
					if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
			} else SymmetriesFound = false;
			//read in the vector block
			ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*maxfuncs]), maxfuncs, imaxorb);
			iorb += imaxorb;
			Buffer->SkipnLines(1);	//Skip blank line between blocks
		}
		if (!SymmetriesFound) {
			OrbSet->SymType = {};
		}			
		OrbSet->ReSize(NumNOrbs, 0);
	}
	catch (...) {
		MMP_LOG_CAUGHT("reading the MCSCF diabatic orbitals");
		OrbSet.reset();
	}
	if (OrbSet) {
		OrbSet->SetOrbitalOccupancy(NumNOrbs, 0);	//We should know the occupation # for all natural orbs.
		AddOrbitalSet(std::move(OrbSet));
	}
}

//Reads in a general set of eigenvectors from a GAMESS log file. The number of beta
//orbitals is used only to indicate the need to read in both alpha and beta sets.
//It is possible that there will be fewer orbitals than NumOrbs. If so then this
//routine will (hopefully) recognize that and truncate the read.
OrbitalRec * Frame::ParseGAMESSEigenVectors(BufferFile * Buffer, long NumFuncs, long NumOrbs,
		long NumBetaOrbs, const long & NumOccAlpha, const long & NumOccBeta,
		const TypeOfWavefunction & method, Progress * lProgress) {
	long	iorb=0, imaxorb, maxfuncs, TestOrb, LinePos, ScanErr, jorb, OrbitalOffset=0;
	int		nChar;
	float	*Vectors, *lEnergy;
	std::string * SymType;
	char Line[kMaxLineLength + 1];

	maxfuncs = NumFuncs;	//Always true
	std::unique_ptr<OrbitalRec> OrbSet;
	try {
		OrbSet = std::make_unique<OrbitalRec>(NumOrbs, (NumBetaOrbs ? NumOrbs : 0), NumFuncs);
		Vectors = DataOrNull(OrbSet->Vectors);
		lEnergy = DataOrNull(OrbSet->Energy);
		SymType = DataOrNull(OrbSet->SymType);
		OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::RHF);
		OrbSet->setOrbitalType(TypeOfOrbital::OptimizedOrbital);

		//UHF orbs are not always organized in the same format
		//To simplify just search for the 1 denoting the first vector
		if (NumBetaOrbs) Buffer->LocateKeyWord("1", 1, -1);
		while (iorb<NumOrbs) {
				// Allow a little backgrounding and user cancels
				if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
					return NULL;
				}
			imaxorb = std::min(10L, NumOrbs-iorb);	//Max of 10 orbitals per line
			Buffer->GetLine(Line);
			LinePos = 0;
			for (jorb=0; jorb<imaxorb; jorb++) {
				ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
				//Dmitri's npreo option skips printing of the first n orbitals. Need to handle a case
				//where the orbital printout doesn't start at 1.
				if ((iorb+jorb+1)==1) {
					if (ScanErr && (TestOrb > 1)) {
						OrbitalOffset = TestOrb - 1;
						OrbSet->setStartingOrbitalOffset(OrbitalOffset);
					}
				}
				if (ScanErr && (TestOrb==jorb+iorb+OrbitalOffset+1)) LinePos += nChar;
				else {
					imaxorb = jorb;
					if (jorb==0) {	//No more orbitals found
						imaxorb = 0;
						NumOrbs = iorb;
					}
					break;
				}
			}
			if (imaxorb > 0) {
					//read in energy and the symmetry of each orbital (ie. A1 A2 B1É)
				//First comes the orbital energy. Unfortunately for very large system the numbers
				//can run together (no space in the output format) or exceed the field width (***'s)
				//Since that will probably only happen for very high energy orbitals (that don't
				//matter chemically) just use the last "good" value and echo a warning.
				//This will flag the case with *'s , but not when the values run together.
				Buffer->GetLine(Line);
				if (strlen(Line) <= 0) Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital energies
					ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(lEnergy[iorb+jorb]),&nChar);
					if (ScanErr <= 0) {
						LogWarning("Error parsing the energy for orbital %ld. Using last energy and continuing.", iorb+jorb);
						if ((iorb+jorb)>0) lEnergy[iorb+jorb] = lEnergy[iorb+jorb-1];
						jorb++;
						while (jorb <imaxorb) {
							lEnergy[iorb+jorb] = lEnergy[iorb+jorb-1];
							jorb++;
						}
					}
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
				Buffer->GetLine(Line);
				if ((strlen(Line) > 0)&&SymType) {
					LinePos = 0;
					for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
						ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
						if (ScanErr <= 0) throw DataError();	//Looks like the MO's are not complete
						LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
					}
				} else if (SymType) {
					OrbSet->SymType = {};
					SymType = NULL;
				}
					//read in the vector block
				ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*maxfuncs]), maxfuncs, imaxorb);
				iorb += imaxorb;
				Buffer->SkipnLines(1);	//Skip blank line between blocks
			}
		}
		OrbSet->ReSize(NumOrbs, (NumBetaOrbs?NumOrbs:0));
		if (NumBetaOrbs) {
			OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::UHF);
			Vectors = DataOrNull(OrbSet->VectorsB);
			lEnergy = DataOrNull(OrbSet->EnergyB);
			SymType = DataOrNull(OrbSet->SymTypeB);
			Buffer->BackupnLines(2);
			if (!Buffer->LocateKeyWord("BETA SET",8)) throw DataError();
				//UHF orbs are not always organized in the same format
				//To simplify just search for the 1 denoting the first vector
			Buffer->LocateKeyWord("1", 1, -1);
	//		Buffer->SkipnLines(6);
			iorb=0;

			while (iorb<NumOrbs) {
					// Allow a little backgrounding and user cancels
					if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
						return NULL;
					}
				imaxorb = std::min(10L, NumOrbs-iorb);	//Max of 10 orbitals per line
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {
					ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
					if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
					else {
						imaxorb = jorb;
						if (jorb==0) {	//No more orbitals found
							imaxorb = 0;
							NumOrbs = iorb;
						}
						break;
					}
				}
				if (imaxorb > 0) {
						//First comes the orbital energy. Unfortunately for very large system the numbers
						//can run together (no space in the output format) or exceed the field width (***'s)
						//Since that will probably only happen for very high energy orbitals (that don't
						//matter chemically) just use the last "good" value and echo a warning.
					Buffer->GetLine(Line);
					if (strlen(Line) <= 0) Buffer->GetLine(Line);
					LinePos = 0;
					for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital energies
						ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(lEnergy[iorb+jorb]),&nChar);
						if (ScanErr <= 0) {
							LogWarning("Error parsing the energy for orbital %ld. Using last energy and continuing.", iorb+jorb);
							if ((iorb+jorb)>0) lEnergy[iorb+jorb] = lEnergy[iorb+jorb-1];
							jorb++;
							while (jorb <imaxorb) {
								lEnergy[iorb+jorb] = lEnergy[iorb+jorb-1];
								jorb++;
							}
						}
						LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
					}
					Buffer->GetLine(Line); // Read in the symmetry of each orbital (ie. A1 A2 B1É)
					if ((strlen(Line) > 0)&&SymType) {
						LinePos = 0;
						for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
							ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
							if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
							LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
						}
					} else if (SymType) {
						OrbSet->SymTypeB = {};
						SymType = NULL;
					}
						//read in the vector block
					ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*maxfuncs]), maxfuncs, imaxorb);
					iorb += imaxorb;
					Buffer->SkipnLines(1);	//Skip blank line between blocks
				}
			}
		}
	}
	catch (...) {
		MMP_LOG_CAUGHT("reading the eigenvectors");
		OrbSet.reset();
	}
	if (OrbSet != NULL) {
		if ((OrbSet->getNumAlphaOrbitals() + OrbSet->getNumBetaOrbitals())<=0) {
			OrbSet.reset();
		} else {
			OrbSet->SetOrbitalOccupancy(NumOccAlpha, NumOccBeta);
			OrbSet->setOrbitalWavefunctionType(method);
			return AddOrbitalSet(std::move(OrbSet));
		}
	}
	return NULL;
}
/// Whether the file gives the coefficients of this shell over spherical harmonics. (The s and p
/// functions are the same either way: Molden always writes p as x, y, z.)
static bool IsMolDenSpherical(const BasisShell & shell, const MolDenFunctions & functions) {
	return shell.ShellType >= DShell && shell.ShellType <= IShell &&
		   functions.spherical[shell.ShellType];
}
/// Rewrites a vector over the functions of the file, in the file's order, over the Cartesian
/// functions of the basis in the internal order.
static std::vector<float> MolDenVectorToInternal(const BasisSet & basis,
												 const MolDenFunctions & functions,
												 const std::vector<float> & fileVector) {
	// The Molden order of the Cartesian f functions (xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz)
	// differs from the internal one (xxx yyy zzz xxy xxz xyy yyz xzz yzz xyz, see ShellAngularF).
	// The orders of the s, p, d and g functions agree; Molden defines none for h and i.
	constexpr int kCartesianF[10] = {0, 1, 2, 4, 5, 3, 8, 6, 7, 9};
	std::vector<float> result;
	const float * source = fileVector.data();
	for (const BasisShell & shell : basis.Shells) {
		const bool spherical = IsMolDenSpherical(shell, functions);
		const long count = shell.GetNumFuncs(spherical);
		if (spherical) {
			std::vector<float> coefficients(source, source + count);
			if (functions.orcaSigns) { // the order is m = 0, +1, -1, +2, -2, +3, -3, +4, -4, ...
				for (long i = 5; i < std::min(count, 9L); i++) coefficients[i] = -coefficients[i];
			}
			const std::vector<float> cartesian =
				mmp::SphericalToCartesian(shell.ShellType, coefficients.data());
			result.insert(result.end(), cartesian.begin(), cartesian.end());
		} else if (shell.ShellType == FShell) {
			for (int function : kCartesianF) result.push_back(source[function]);
		} else {
			result.insert(result.end(), source, source + count);
		}
		source += count;
	}
	return result;
}
void Frame::ReadMolDenOrbitals(BufferFile * Buffer, const BasisSet & basis,
							   const MolDenFunctions & functions) {
	const long NumFuncs = basis.GetNumBasisFuncs(false);
	long NumFileFuncs = 0; // the length of a vector in the file
	for (const BasisShell & shell : basis.Shells)
		NumFileFuncs += shell.GetNumFuncs(IsMolDenSpherical(shell, functions));
	//We don't have a lot of information about the orbitals so assume the largest case

	std::unique_ptr<OrbitalRec> OrbSet;
	try {
		//There doesn't seem to be a good way to predetermine the number of orbitals so dimension a 
		//worse case
		OrbSet = std::make_unique<OrbitalRec>(NumFuncs, NumFuncs, NumFuncs);
		char	Line[kMaxLineLength+1];
		bool	done=false;
		long alphaCount=0, betaCount=0;
		
		while (!done && (Buffer->GetFilePos()<Buffer->GetFileSize())) {
			float * vector = NULL, energy=0.0, occ=-1;
			bool header=true, good=true, alphaSpin=true;
			char symLabel[kMaxSymLabelLength + 1] = "";
			while (header) {
				Buffer->GetLine(Line);
				if (FindKeyWord(Line,"[",1)>=0) {
					good = false;
					done = true;
					break;
				}
				long p;
				if ((p=FindKeyWord(Line, "ENE=", 4))>=0) {
					ConvertExponentStyle(Line);
					energy = mmp::FloatAt(Line, p + 4).value_or(energy);
				} else if (FindKeyWord(Line, "SPIN=", 5)>=0) {
					if (FindKeyWord(Line, "BETA", 4)>=0) alphaSpin = false;
				} else if ((p=FindKeyWord(Line, "OCCUP=", 6))>=0) {
					ConvertExponentStyle(Line);
					occ = mmp::FloatAt(Line, p + 6).value_or(occ);
				} else if ((p=FindKeyWord(Line, "SYM=", 4))>=0) {
					static_assert(kMaxSymLabelLength == 31, "the width below is the label length");
					if (sscanf(&(Line[p + 4]), "%31s", symLabel) != 1) symLabel[0] = '\0';
				} else {
					int test;
					float junk;
					ConvertExponentStyle(Line);
					if (sscanf(Line, "%d %f", &test, &junk) == 2 ) {//start of the vector
						Buffer->BackupnLines(1);
						header = false;
						break;
					}
				}
			}
			if (!good) break;
			if (alphaSpin) {
				vector = &(OrbSet->Vectors[alphaCount*NumFuncs]);
				OrbSet->Energy[alphaCount] = energy;
				if (occ > -1.0) {
					if (OrbSet->OrbOccupation.empty()) {
						OrbSet->OrbOccupation.assign(NumFuncs, 0.0f);
					}
					OrbSet->OrbOccupation[alphaCount] = occ;
				}
				OrbSet->SymType[alphaCount] = symLabel;
			} else {
				vector = &(OrbSet->VectorsB[betaCount*NumFuncs]);
				OrbSet->EnergyB[betaCount] = energy;
				if (occ > -1.0) {
					if (OrbSet->OrbOccupationB.empty()) {
						OrbSet->OrbOccupationB.assign(NumFuncs, 0.0f);
					}
					OrbSet->OrbOccupationB[betaCount] = occ;
				}
				OrbSet->SymTypeB[betaCount] = symLabel;
			}

			std::vector<float> fileVector(NumFileFuncs);
			for (int i = 0; i < NumFileFuncs; i++) { //loop over the vector itself
				Buffer->GetLine(Line);
				ConvertExponentStyle(Line);
				int iline;
				float vec;
				if (sscanf(Line, "%d %f", &iline, &vec) == 2) {
					if (iline != (i+1)) throw DataError();
					fileVector[i] = vec;
				} else throw DataError();
			}
			const std::vector<float> internal =
				MolDenVectorToInternal(basis, functions, fileVector);
			std::copy(internal.begin(), internal.end(), vector);
			if (alphaSpin) alphaCount++;
			else betaCount++;
		}
		
		OrbSet->NumAlphaOrbs = alphaCount;
		if (!OrbSet->OrbOccupation.empty()) OrbSet->NumOccupiedAlphaOrbs = alphaCount;
		OrbSet->NumBetaOrbs = betaCount;
		if (!OrbSet->OrbOccupationB.empty()) OrbSet->NumOccupiedBetaOrbs = betaCount;
	} catch (const FileError &) { //the file ends inside an orbital
		throw;
	} catch (...) { //a layout this reader does not know, such as omitted zeros
		MMP_LOG_CAUGHT("reading the MolDen orbitals");
		LogMessage("The orbitals of the MolDen file cannot be read and are left out.");
		OrbSet.reset();
	}
	AddOrbitalSet(std::move(OrbSet));
}
//Handle CI vectors
void Frame::ParseGAMESSCIVectors(BufferFile * Buffer, long NumFuncs, Progress * lProgress) {
	long	iorb, jorb, imaxorb=0, NumNOrbs=0, TestOrb,
			ScanErr, LinePos;
	int		nChar;
	float	*Vectors, *OccNums;
	char Line[kMaxLineLength + 1];
	std::string * SymType = NULL;
	std::unique_ptr<OrbitalRec> OrbSet;

	if (Buffer->LocateKeyWord("NATURAL ORBITALS", 16)) {
		try {
			Buffer->SkipnLines(3); //setup to beginning of the first block
			bool	Style = false;
			long begPos = Buffer->GetFilePos();
				//Determine the style of the orbital output
			Buffer->SkipnLines(1);
			Buffer->GetLine(Line);
			size_t t = strlen(Line);
			if (t > 5) Style=true;
			Buffer->SetFilePos(begPos);

			OrbSet = std::make_unique<OrbitalRec>(NumFuncs, 0, NumFuncs);
			OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::CI);
			OrbSet->setOrbitalType(TypeOfOrbital::NaturalOrbital);

			Vectors = DataOrNull(OrbSet->Vectors);
			OrbSet->Energy = {};
			if (Style) {
				if (OrbSet->SymType.empty()) {
					OrbSet->SymType.assign(NumFuncs, std::string());
				}
				SymType = DataOrNull(OrbSet->SymType);
			} else {
				OrbSet->SymType = {};	//symmetry labels are not printed for NO's
			}
			OrbSet->OrbOccupation.assign(NumFuncs, 0.0f);
			OccNums = DataOrNull(OrbSet->OrbOccupation);

			iorb=0;
			NumNOrbs = NumFuncs;
			while (iorb<NumNOrbs) {
					// Allow a little backgrounding and user cancels
					if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
						return;
					}
				imaxorb = std::min(10L, NumNOrbs-iorb);	//Max of 10 orbitals per line
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {
					ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
					if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
					else {
						imaxorb = jorb;
						if (jorb==0) {	//No more orbitals found
							imaxorb = 0;
							NumNOrbs = iorb;
						}
						break;
					}
				}
				if (imaxorb <= 0) break;
				if (!Style) Buffer->SkipnLines(1);	//Skip blank line
					//first read in the orbital occupation number of each orbital
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital occupations
					ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(OccNums[iorb+jorb]),&nChar);
					if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
				if (Style) {	//New style has orbital symmetries
					Buffer->GetLine(Line);
					if (strlen(Line) > 0) {
						LinePos = 0;
						for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
							ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
							if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
							LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
						}
					}
				} else	//old style has blank line
					Buffer->SkipnLines(1);	//skip blank line
					//orbital symetries are not printed for Natural orbitals
					//read in the vector block
				ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*NumFuncs]), NumFuncs, imaxorb);
				iorb += imaxorb;
				Buffer->SkipnLines(1);	//Skip blank line between blocks
			}
		}
		catch (...) {
			MMP_LOG_CAUGHT("reading the CI natural orbitals");
			OrbSet.reset();
		}
		if (OrbSet) {	//the catch above discards the set when the vectors are cut short
			OrbSet->NumAlphaOrbs = NumNOrbs;
			OrbSet->NumOccupiedAlphaOrbs = NumNOrbs;
			AddOrbitalSet(std::move(OrbSet));
		}
	}
}
//Handle EOM-CC natural orbitals
void Frame::ParseGAMESSEOM_CC_Vectors(BufferFile * Buffer, long NumFuncs, Progress * lProgress) {
	long	iorb, jorb, imaxorb=0, NumNOrbs=0, TestOrb,
	ScanErr, LinePos;
	int		nChar;
	float	*Vectors, *OccNums;
	char Line[kMaxLineLength + 1];
	std::string * SymType = NULL;
	std::unique_ptr<OrbitalRec> OrbSet;

	if (Buffer->LocateKeyWord("NATURAL ORBITALS", 16)) {
		try {
			Buffer->SetFilePos(Buffer->FindBlankLine());
			Buffer->SkipnLines(1);
			lProgress->ChangeText("Reading EOM-CC Natural Orbitals");

			OrbSet = std::make_unique<OrbitalRec>(NumFuncs, 0, NumFuncs);
			OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::EOM_CC);
			OrbSet->setOrbitalType(TypeOfOrbital::NaturalOrbital);

			Vectors = DataOrNull(OrbSet->Vectors);
			OrbSet->Energy = {};
			if (OrbSet->SymType.empty()) {
				OrbSet->SymType.assign(NumFuncs, std::string());
			}
			SymType = DataOrNull(OrbSet->SymType);
			OrbSet->OrbOccupation.assign(NumFuncs, 0.0f);
			OccNums = DataOrNull(OrbSet->OrbOccupation);
			
			iorb=0;
			NumNOrbs = NumFuncs;
			while (iorb<NumNOrbs) {
				// Allow a little backgrounding and user cancels
				if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
					return;
				}
				imaxorb = std::min(10L, NumNOrbs-iorb);	//Max of 10 orbitals per line
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {
					ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
					if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
					else {
						imaxorb = jorb;
						if (jorb==0) {	//No more orbitals found
							imaxorb = 0;
							NumNOrbs = iorb;
						}
						break;
					}
				}
				if (imaxorb <= 0) break;
				//first read in the orbital occupation number of each orbital
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital occupations
					ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(OccNums[iorb+jorb]),&nChar);
					if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
				Buffer->GetLine(Line);
				if (strlen(Line) > 0) {
					LinePos = 0;
					for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
						ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
						if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
						LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
					}
				}
				//read in the vector block
				ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*NumFuncs]), NumFuncs, imaxorb);
				iorb += imaxorb;
				Buffer->SkipnLines(1);	//Skip blank line between blocks
			}
		}
		catch (...) {
			MMP_LOG_CAUGHT("reading the EOM-CC natural orbitals");
			OrbSet.reset();
		}
		if (OrbSet) {	//the catch above discards the set when the vectors are cut short
			OrbSet->NumAlphaOrbs = NumNOrbs;
			OrbSet->NumOccupiedAlphaOrbs = NumNOrbs;
			AddOrbitalSet(std::move(OrbSet));
		}
	}
}
//Parse UHF Natural Orbitals
//
void Frame::ParseUHFNOs(BufferFile * Buffer, long NumFuncs, Progress * lProgress) {
	long	iorb, jorb, imaxorb=0, NumNOrbs=0, TestOrb,
	ScanErr, LinePos;
	int		nChar;
	float	*Vectors, *OccNums;
	char Line[kMaxLineLength + 1];
	std::string * SymType = NULL;
	std::unique_ptr<OrbitalRec> OrbSet;

	try {
		Buffer->SetFilePos(Buffer->FindBlankLine());
		Buffer->SkipnLines(1);

		OrbSet = std::make_unique<OrbitalRec>(NumFuncs, 0, NumFuncs);
		OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::UHF);
		OrbSet->setOrbitalType(TypeOfOrbital::NaturalOrbital);

		Vectors = DataOrNull(OrbSet->Vectors);
		OrbSet->Energy = {};
		if (OrbSet->SymType.empty()) {
			OrbSet->SymType.assign(NumFuncs, std::string());
		}
		SymType = DataOrNull(OrbSet->SymType);
		OrbSet->OrbOccupation.assign(NumFuncs, 0.0f);
		OccNums = DataOrNull(OrbSet->OrbOccupation);
		
		iorb=0;
		NumNOrbs = NumFuncs;
		while (iorb<NumNOrbs) {
			// Allow a little backgrounding and user cancels
			if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
				return;
			}
			imaxorb = std::min(10L, NumNOrbs-iorb);	//Max of 10 orbitals per line
			Buffer->GetLine(Line);
			LinePos = 0;
			for (jorb=0; jorb<imaxorb; jorb++) {
				ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
				if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
				else {
					imaxorb = jorb;
					if (jorb==0) {	//No more orbitals found
						imaxorb = 0;
						NumNOrbs = iorb;
					}
					break;
				}
			}
			if (imaxorb <= 0) break;
			//first read in the orbital occupation number of each orbital
			Buffer->GetLine(Line);
			LinePos = 0;
			for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital occupations
				ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(OccNums[iorb+jorb]),&nChar);
				if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
				LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
			}
			Buffer->GetLine(Line);
			if (strlen(Line) > 0) {
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {	//Get the orbital symmetries
					ScanErr = ScanSymLabel(&(Line[LinePos]), SymType[iorb + jorb], nChar);
					if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
					LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
				}
			}
			//read in the vector block
			ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*NumFuncs]), NumFuncs, imaxorb);
			iorb += imaxorb;
			Buffer->SkipnLines(1);	//Skip blank line between blocks
		}
	}
	catch (...) {
		MMP_LOG_CAUGHT("reading the UHF natural orbitals");
		OrbSet.reset();
	}
	if (OrbSet) {
		OrbSet->NumAlphaOrbs = NumNOrbs;
		OrbSet->NumOccupiedAlphaOrbs = NumNOrbs;
		if ((OrbSet->getNumAlphaOrbitals() + OrbSet->getNumBetaOrbitals())<=0) {
			OrbSet.reset();
		} else {
			AddOrbitalSet(std::move(OrbSet));
		}
	}
}
//Parse TD-DFT Natural Orbitals
//
void Frame::ParseTDDFTNOs(BufferFile * Buffer, long NumFuncs, Progress * lProgress) {
	long	iorb, jorb, imaxorb=0, NumNOrbs=0, TestOrb,
	ScanErr, LinePos;
	int		nChar;
	float	*Vectors, *OccNums;
	char	Line[kMaxLineLength+1];
	std::unique_ptr<OrbitalRec> OrbSet;

	try {
		Buffer->SetFilePos(Buffer->FindBlankLine());
		Buffer->SkipnLines(1);

		OrbSet = std::make_unique<OrbitalRec>(NumFuncs, 0, NumFuncs);
		OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::TDDFT);
		OrbSet->setOrbitalType(TypeOfOrbital::NaturalOrbital);

		Vectors = DataOrNull(OrbSet->Vectors);
		OrbSet->Energy = {};
		OrbSet->SymType = {};
		OrbSet->OrbOccupation.assign(NumFuncs, 0.0f);
		OccNums = DataOrNull(OrbSet->OrbOccupation);
		
		iorb=0;
		NumNOrbs = NumFuncs;
		while (iorb<NumNOrbs) {
			// Allow a little backgrounding and user cancels
			if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
				return;
			}
			imaxorb = std::min(10L, NumNOrbs-iorb);	//Max of 10 orbitals per line
			Buffer->GetLine(Line);
			LinePos = 0;
			for (jorb=0; jorb<imaxorb; jorb++) {
				ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
				if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
				else {
					imaxorb = jorb;
					if (jorb==0) {	//No more orbitals found
						imaxorb = 0;
						NumNOrbs = iorb;
					}
					break;
				}
			}
			if (imaxorb <= 0) break;
			//first read in the orbital occupation number of each orbital
			Buffer->GetLine(Line);	//blank
			Buffer->GetLine(Line);
			LinePos = 0;
			for (jorb=0; jorb<imaxorb; jorb++) {//Grab the orbital occupations
				ScanErr = sscanf(&(Line[LinePos]), "%f%n", &(OccNums[iorb+jorb]),&nChar);
				if (ScanErr<=0) throw DataError();	//Looks like the MO's are not complete
				LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
			}
			Buffer->GetLine(Line);
			//read in the vector block
			ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*NumFuncs]), NumFuncs, imaxorb);
			iorb += imaxorb;
			Buffer->SkipnLines(1);	//Skip blank line between blocks
		}
	}
	catch (...) {
		MMP_LOG_CAUGHT("reading the TDDFT natural orbitals");
		OrbSet.reset();
	}
	if (OrbSet) {
		OrbSet->NumAlphaOrbs = NumNOrbs;
		OrbSet->NumOccupiedAlphaOrbs = NumNOrbs;
		if ((OrbSet->getNumAlphaOrbitals() + OrbSet->getNumBetaOrbitals())<=0) {
			OrbSet.reset();
		} else {
			AddOrbitalSet(std::move(OrbSet));
		}
	}
}
//Parse a set of Localized MOs from a GAMESS log file. Note that
//there is no symmetry or orbital energy information available.
OrbitalRec * Frame::ParseGAMESSLMOs(BufferFile * Buffer, long NumFuncs, long NumAlphaOrbs,
		long NumOccBeta, Progress * lProgress, bool OrientedSet) {
	long	iorb=0, imaxorb, maxfuncs, TestOrb, LinePos, ScanErr;
	int		nChar;
	float	*Vectors;
	char	Line[150];

	maxfuncs = NumFuncs;	//Always true
	if (NumAlphaOrbs <= 0) throw DataError();
	std::unique_ptr<OrbitalRec> TargetSet;
	try {
		TargetSet = std::make_unique<OrbitalRec>(NumAlphaOrbs, NumOccBeta, NumFuncs);
		if (!OrientedSet) {
			TargetSet->setOrbitalType(TypeOfOrbital::LocalizedOrbital);
		} else {
			TargetSet->setOrbitalType(TypeOfOrbital::OrientedLocalizedOrbital);
		}
	//	TargetSet->setOrbitalWavefunctionType(RHF);
		Vectors = DataOrNull(TargetSet->Vectors);
		TargetSet->Energy = {};
		TargetSet->SymType = {};
		if (NumOccBeta) {
			TargetSet->EnergyB = {};
			TargetSet->SymTypeB = {};
		}

		while (iorb<NumAlphaOrbs) {
				// Allow a little backgrounding and user cancels
				if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
					return NULL;
				}
			imaxorb = std::min(10L, NumAlphaOrbs-iorb);	//Max of 10 orbitals per line
			Buffer->GetLine(Line);
			LinePos = 0;
			for (long jorb=0; jorb<imaxorb; jorb++) {
				ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
				if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
				else {
					imaxorb = jorb;
					if (jorb==0) {	//No more orbitals found
						imaxorb = 0;
						NumAlphaOrbs = iorb;
					}
					break;
				}
			}
			if (imaxorb > 0) {
				Buffer->SkipnLines(1);	//Skip blank line
					//read in the vector block
				ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*maxfuncs]), maxfuncs, imaxorb);
				iorb += imaxorb;
				Buffer->SkipnLines(1);	//Skip blank line between blocks
			}
		}
		if (NumOccBeta) {
			TargetSet->setOrbitalWavefunctionType(TypeOfWavefunction::UHF);
			Vectors = DataOrNull(TargetSet->VectorsB);
				//GAMESS now punchs out the Fock operator for ruedenburg type localization
				//which I need to skip if it is present
			if (Buffer->LocateKeyWord("FOCK OPERATOR FOR THE LOCALIZED ORBITALS",40))
				Buffer->SkipnLines(1);
			if (!Buffer->LocateKeyWord("LOCALIZED ORBITALS",18)) throw DataError();
			Buffer->SkipnLines(2);
			iorb=0;

			while (iorb<NumOccBeta) {
					// Allow a little backgrounding and user cancels
					if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
						return NULL;
					}
				imaxorb = std::min(10L, NumOccBeta-iorb);	//Max of 10 orbitals per line
				Buffer->GetLine(Line);
				LinePos = 0;
				for (long jorb=0; jorb<imaxorb; jorb++) {
					ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
					if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
					else {
						imaxorb = jorb;
						if (jorb==0) {	//No more orbitals found
							imaxorb = 0;
							NumOccBeta = iorb;
						}
						break;
					}
				}
				if (imaxorb > 0) {
					Buffer->SkipnLines(1);	//Skip blank line
						//read in the vector block
					ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*maxfuncs]), maxfuncs, imaxorb);
					iorb += imaxorb;
					Buffer->SkipnLines(1);	//Skip blank line between blocks
				}
			}
		}
		TargetSet->ReSize(NumAlphaOrbs, NumOccBeta);
	}
	catch (...) {
		MMP_LOG_CAUGHT("reading the localized orbitals");
		TargetSet.reset();
	}
	OrbitalRec * result = AddOrbitalSet(std::move(TargetSet));
	//Kludge for Jan
	//	if (!Orbs->EigenVectors && NumAlphaOrbs == 1) {
	//		Orbs->EigenVectors = Orbs->LocalOrbitals;
	//		Orbs->LocalOrbitals = NULL;
	//		Orbs->NumOccupiedAlphaOrbs = 1;
	//		if (NumOccBeta == 1) Orbs->NumOccupiedBetaOrbs = 1;
	//	}
	return result;
}
void Frame::ParseGVBGIOrbitals(BufferFile * Buffer, const long & NumFuncs, const long & NumGVBPairs, Progress * lProgress) {
	long	iorb, imaxorb, TestOrb, LinePos, ScanErr, jorb, NumOrbs;
	int		nChar;
	char	Line[kMaxLineLength+1];
	NumOrbs = NumFuncs;

	for (long iPair=0; iPair<NumGVBPairs; iPair++) {
		// the next non-blank line should be "PAIR n"
		if (!Buffer->LocateKeyWord("PAIR", 4, Buffer->GetFilePos() + 250)) {
			LogMessage("Unable to locate an expected set of GVB pair orbitals. Skipped.");
			break;	//If PAIR does not appear in the next few lines something is incorrect
		}
		Buffer->SkipnLines(2);

		std::unique_ptr<OrbitalRec> OrbSet;
		iorb=0;
		
		try {
			OrbSet = std::make_unique<OrbitalRec>(NumFuncs, 0, NumFuncs);
			OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::GVB);
			OrbSet->setOrbitalType(TypeOfOrbital::NaturalOrbital);

			float * Vectors = DataOrNull(OrbSet->Vectors);
			OrbSet->Energy = {};
			OrbSet->SymType = {};	//symmetry labels are not printed for NO's

			while (iorb<NumOrbs) {
					// Allow a little backgrounding and user cancels
					if (!lProgress->UpdateProgress(Buffer->GetPercentRead())) {
						return;
					}
				imaxorb = std::min(10L, NumOrbs-iorb);	//Max of 10 orbitals per line
				Buffer->GetLine(Line);
				LinePos = 0;
				for (jorb=0; jorb<imaxorb; jorb++) {
					ScanErr = sscanf(&(Line[LinePos]), "%ld%n", &TestOrb, &nChar);
					if (ScanErr && (TestOrb==jorb+iorb+1)) LinePos += nChar;
					else {
						imaxorb = jorb;
						if (jorb==0) {	//No more orbitals found
							imaxorb = 0;
							NumOrbs = iorb;
						}
						break;
					}
				}
				Buffer->SkipnLines(1);
				if (imaxorb > 0) {
						//read in the vector block
					ReadGAMESSlogVectors(Buffer, &(Vectors[iorb*NumFuncs]), NumFuncs, imaxorb);
					iorb += imaxorb;
					Buffer->SkipnLines(1);	//Skip blank line between blocks
				}
			}
		}
		catch (...) {
			MMP_LOG_CAUGHT("reading the GVB GI orbitals");
			OrbSet.reset();
		}
		if (OrbSet != NULL) {
			OrbSet->ReSize(NumOrbs, 0);
			AddOrbitalSet(std::move(OrbSet));
		}
		Buffer->BackupnLines(2);
	}
}

void Frame::ReadMP2Vectors(BufferFile * Buffer, BufferFile * DatBuffer, long NumFuncs, Progress * /*lProgress*/,
	long * readflag) {

	if (*readflag == 1) {	//If first pass query the user about reading vectors
        // 1 = Yes
        // 0 = No
        if (AskYesNo("Do you wish to read the MP2 natural orbitals from the .dat file?"))
            *readflag = 1;
        else
            *readflag = 0;
	}
	if (!*readflag) return;
	
	OwnedBufferFile openedDat;	// closes a .dat file opened here on every way out
	if (!DatBuffer) {
		openedDat = OpenDatFile();
		DatBuffer = openedDat.get();
	}
	if (DatBuffer) {
		DatBuffer->SetFilePos(0);
		*readflag = 2;
			bool found = false;
			char Line[kMaxLineLength];
			while (!found && DatBuffer->LocateKeyWord("MP2 NATURAL ORBITALS, E(MP2)=", 29, -1)) {
				DatBuffer->GetLine(Line);
				const auto testEnergy = mmp::DoubleAt(Line, 30);
				if (testEnergy && (fabs(*testEnergy - GetMP2Energy()) < 1.0e-8)) found = true;
			}
		if (found) {	//Found the correct MP2 vectors
			std::unique_ptr<OrbitalRec> OrbSet;
			try {
				OrbSet = std::make_unique<OrbitalRec>(NumFuncs, 0, NumFuncs);

				//				OrbSet->ReadVecGroup(DatBuffer, NumFuncs, 0);
				OrbSet->ReadVecGroup(DatBuffer, NumFuncs, TypeOfWavefunction::RHFMP2);

				long lNumOrbs = OrbSet->NumAlphaOrbs;
				OrbSet->OrbOccupation.assign(lNumOrbs, 0.0f);
				float * OccNums = DataOrNull(OrbSet->OrbOccupation);
				Buffer->GetLine(Line);
					long scanerr, LinePos;
					int nchar;
				LinePos = 0;
				for (long ifunc=0; ifunc<lNumOrbs; ifunc++) {
					scanerr = sscanf(&(Line[LinePos]), "%f%n", &(OccNums[ifunc]), &nchar);
					if (scanerr != 1) {
						Buffer->GetLine(Line);
						LinePos = 0;
						scanerr = sscanf(Line, "%f%n", &(OccNums[ifunc]), &nchar);
						if (scanerr != 1) throw DataError();
					}
					LinePos += nchar;
				}
				OrbSet->NumOccupiedAlphaOrbs = lNumOrbs;
			}
			catch (...) {
				MMP_LOG_CAUGHT("reading the MP2 natural orbitals");
				OrbSet.reset();
			}
			if (OrbSet) {
				OrbSet->setOrbitalWavefunctionType(TypeOfWavefunction::RHFMP2);
				OrbSet->setOrbitalType(TypeOfOrbital::NaturalOrbital);
				AddOrbitalSet(std::move(OrbSet));
			}
		}
	}
}


//call to read in the coefficient vectors for orbitals. This routine reads one block
//of vectors which is in the same format for all wavefunction types. You should call
//with the Buffer positioned at the beginning of the line containing the first
//coef. and the Vectors positioned to accept it.
void ReadGAMESSlogVectors(BufferFile * Buffer, float *Vectors, long MaxFuncs, long NumFuncs) {
	long	LinePos, iorb;
	int		nChar = 0;
	char	LineText[kMaxLineLength+1];

	for (long ifunc=0; ifunc<MaxFuncs; ifunc++) {
		Buffer->GetLine(LineText);
		LinePos = 15;	//skip past the junk at the beginning of each line
		if (isalpha(LineText[LinePos])) LinePos++;
		for (iorb=0; iorb<NumFuncs; iorb++) {	//get the coef for each orbital/function
			if (sscanf(&(LineText[LinePos]), "%f%n", &(Vectors[ifunc + iorb * MaxFuncs]), &nChar) !=
				1)
				throw DataError();
			LinePos+=nChar;		//nChar contains the number of char's read by sscanf including spaces
		}
	}
}
