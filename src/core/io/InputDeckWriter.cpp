/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	InputDeckWriter.cpp

	GAMESS deck writing outside the groups: MOPAC Z-matrix, $VEC, InputData::WriteInputFile
	Split out of InputData.cpp; the code is unchanged.
*/

#include "Globals.h"
#include "InputData.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "myFiles.h"
#include "GlobalExceptions.h"
#include "Log.h"
#include <memory>
#include "BasisSet.h"
#include "Internals.h"
#include "Prefs.h"
#include "StringFormat.h"
#include <ctype.h>
#include <stdio.h>
#include <string.h>
#include "XML.hpp"
#include "CML.h"
#include <cctype>
#include <sstream>


void MOPacInternals::WriteZMATToFile(BufferFile * File) {
	File->WriteLine(" $ZMAT IZMAT(1)=", false);
	for (long i=3; i<Count; i+=3) {
		if (i>9) File->WriteLine(", ", false);
		File->WriteLine(mmp::Format("1,%ld,%ld, ", (i+3)/3, ConnectionAtoms[i]+1), false);
		if (i>3) {
			File->WriteLine(mmp::Format("2,%ld,%ld,%ld, ", (i+3)/3, ConnectionAtoms[i]+1, ConnectionAtoms[i+1]+1), false);
			if (i>6) {
				File->WriteLine(mmp::Format("3,%ld,%ld,%ld,%ld", (i+3)/3, ConnectionAtoms[i]+1,
					ConnectionAtoms[i+1]+1, ConnectionAtoms[i+2]+1), false);
			}
		}
	}
	File->WriteLine(" $END", true);
}
void MOPacInternals::WriteCoordinatesToFile(BufferFile * File, MoleculeData * MainData, WinPrefs * Prefs) {
	UpdateAtoms(MainData);	//First make sure the connectivity and values are up to date
	CartesiansToInternals(MainData);
	float unitConversion = 1.0f;
	InputData * lOptions = MainData->GetInputData();
	if (lOptions && lOptions->Data->GetUnits()) unitConversion = kAng2BohrConversion;
		Frame *	cFrame = MainData->GetCurrentFramePtr();

	for (int iatom=0; iatom<cFrame->GetNumAtoms(); iatom++) {
		const std::string AtomLabel = Prefs->GetAtomLabel(cFrame->Atoms[iatom].GetType()-1);
		std::string Out;
		if (iatom==0) Out = mmp::Format("%s", AtomLabel.c_str());
		else if (iatom == 1)
			Out = mmp::Format("%s  %ld %10.5f", AtomLabel.c_str(),
				ConnectionAtoms[3*iatom]+1, Values[3*iatom]*unitConversion);
		else if (iatom == 2)
			Out = mmp::Format("%s   %ld %10.5f  %ld %8.4f",
				AtomLabel.c_str(), ConnectionAtoms[3*iatom]+1, Values[3*iatom]*unitConversion, 
				ConnectionAtoms[3*iatom+1]+1, Values[3*iatom+1]);
		else
			Out = mmp::Format("%s   %ld %10.5f  %ld %8.4f  %ld %8.4f",
				AtomLabel.c_str(), ConnectionAtoms[3*iatom]+1, Values[3*iatom]*unitConversion, 
				ConnectionAtoms[3*iatom+1]+1, Values[3*iatom+1],
				ConnectionAtoms[3*iatom+2]+1, Values[3*iatom+2]);
		File->WriteLine(Out, true);
	}
}
//This if very similar to the prevous function, but the format is a little different
void MOPacInternals::WriteMPCZMatCoordinatesToFile(BufferFile * File, MoleculeData * MainData, WinPrefs * Prefs) {
	UpdateAtoms(MainData);	//First make sure the connectivity and values are up to date
	CartesiansToInternals(MainData);
	float unitConversion = 1.0f;
	InputData * lOptions = MainData->GetInputData();
	if (lOptions && lOptions->Data->GetUnits()) unitConversion = kAng2BohrConversion;
	Frame *	cFrame = MainData->GetCurrentFramePtr();
	
	for (int iatom=0; iatom<cFrame->GetNumAtoms(); iatom++) {
		const std::string AtomLabel = Prefs->GetAtomLabel(cFrame->Atoms[iatom].GetType()-1);
		std::string Out;
		if (iatom==0) Out = mmp::Format("%s", AtomLabel.c_str());
		else if (iatom == 1)
			Out = mmp::Format("%s   %10.5f", AtomLabel.c_str(),
					Values[3*iatom]*unitConversion);
		else if (iatom == 2)
			Out = mmp::Format("%s   %10.5f 0 %8.4f 0 %ld %ld",
					AtomLabel.c_str(), Values[3*iatom]*unitConversion, 
					Values[3*iatom+1], ConnectionAtoms[3*iatom]+1, ConnectionAtoms[3*iatom+1]+1);
		else
			Out = mmp::Format("%s   %10.5f 0 %8.4f 0 %8.4f 0 %ld %ld %ld",
					AtomLabel.c_str(), Values[3*iatom]*unitConversion, Values[3*iatom+1],
					Values[3*iatom+2], ConnectionAtoms[3*iatom]+1,
					ConnectionAtoms[3*iatom+1]+1, ConnectionAtoms[3*iatom+2]+1);
		File->WriteLine(Out, true);
	}
}
void OrbitalRec::WriteVecGroup(BufferFile * File, const long & NumBasisFuncs, const long & OrbCount) const {
//First check for and write out the vec label
	if (!Label.empty()) {	//The label should include any necessary linefeeds
		File->WriteLine(Label.c_str(), true);
	}
//Punch the Group title
	File->WriteLine(" $VEC", true);
//write out the vectors using the GAMESS format (I2,I3,5E15.8)
#ifdef _MSC_VER
//As of VS 2015 Microsoft changed to the normal behavior and removed this function
//so this is only needed with old VS versions.
#if _MSC_VER < 1500
	//Visual studio defaults to using 3 digit exponent output which doesn't fit in the field
	//This function changes that behavior to 2 digits.
	_set_output_format(_TWO_DIGIT_EXPONENT);
#endif
#endif
		long iline, nVec, nn, nOrbs, pOrb;
	if ((OrbCount > 0) && (OrbCount <= NumAlphaOrbs)) nOrbs = OrbCount;
	else nOrbs = NumAlphaOrbs;
		const std::vector<float> * Target = &Vectors;
	for (int ipass=0; ipass<2; ipass++) {
		if (Target->empty()) {
			File->WriteLine("Error in Vectors request!", true);
			return;
		}
		const float * Vector = Target->data();
		nn = 0;	pOrb = 0;
		for (long i=0; i<nOrbs; i++) {
			iline = 1;	nVec = 0;
			pOrb++;
			if (pOrb>=100) pOrb -= 100;
			File->WriteLine(mmp::Format("%2ld%3ld", pOrb, iline), false);
			for (long ivec=0; ivec<NumBasisFuncs; ivec++) {
				File->WriteLine(mmp::Format("%15.8E", Vector[nn]), false);
				nn++;
				nVec++;
				if ((nVec>=5)&&(ivec+1<NumBasisFuncs)) {//wrap line and start the next line
					File->WriteLine("", true);
					iline ++;
					File->WriteLine(mmp::Format("%2ld%3ld", pOrb, iline), false);
					nVec = 0;
				}
			}
			File->WriteLine("", true);
		}
		if (BaseWavefunction ==
			TypeOfWavefunction::UHF) { //Repeat for beta set of orbitals for UHF wavefunctions
			Target = &VectorsB;
			if ((OrbCount > 0) && (OrbCount <= NumBetaOrbs)) nOrbs = OrbCount;
			else nOrbs = NumBetaOrbs;
		} else
			ipass++;
	}
//finish off the group
	File->WriteLine(" $END", true);
}

/// Writes the deck to an open file. Throws FileError if it cannot be written.
void InputData::WriteDeck(FILE * file, MoleculeData * lData, WinPrefs * prefs) {
	lData->PruneUnusedFragments();
	BufferFile buffer(file, true);
	long BasisTest = 0;
	buffer.WriteLine("!   File created by MacMolPlt " wxMacMolPlt_VERSION, true);
	if (Control) Control->WriteToFile(&buffer, this, lData->GetNumElectrons());
	DFT.WriteToFile(&buffer, this);
	if (System) System->WriteToFile(&buffer);
	if (Basis && (Control->GetRunType() != TypeOfRun::G3MP2))
		BasisTest = Basis->WriteToFile(&buffer, lData);
	if (Guess) Guess->WriteToFile(&buffer, this, lData);
	if (SCF) SCF->WriteToFile(&buffer, this);
	if (MP2) MP2->WriteToFile(&buffer, this);
	if (StatPt) StatPt->WriteToFile(&buffer, this);
	if (Hessian) Hessian->WriteToFile(&buffer, this);
	FMO.WriteToFile(&buffer, lData);
	if (Data) Data->WriteToFile(&buffer, lData, prefs, BasisTest);
	if (Guess) Guess->WriteVecGroup(&buffer, lData);
	buffer.Flush();
}

/// Writes the GAMESS input deck for lData to filePath. Returns 1 on success;
/// on failure the user is told and 0 returned.
long InputData::WriteInputFile(const std::string & filePath, MoleculeData * lData,
							   WinPrefs * prefs) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(fopen(filePath.c_str(), "wb"), &fclose);
	if (!file) {
		MessageAlert("Unable to open the file for output.");
		return 0;
	}
	try {
		WriteDeck(file.get(), lData, prefs);
		if (fclose(file.release()) != 0) throw FileError();
	} catch (const MemoryError &) {
		MessageAlert("Not enough memory to open the file for writing.");
		return 0;
	} catch (const FileError & e) {
		MMP_LOG_ERROR("Writing %s: %s", filePath.c_str(), e.what());
		MessageAlert("Error attempting to write file.");
		return 0;
	}
	return 1;
}
