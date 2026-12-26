/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* MoleculeData and SystemGroup readers for the GAMESS input groups in a log file.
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


void MoleculeData::ReadBasisOptions(BufferFile * Buffer) {
	char LineText[kMaxLineLength];
	long LinePos;
	if (Buffer->LocateKeyWord("GBASIS", 6)) {
		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "GBASIS", 6) + 7;
		if (const auto word = mmp::WordAt(LineText, LinePos)) InputOptions->Basis->SetBasis(*word);

		LinePos = FindKeyWord(LineText, "IGAUSS", 6);
		if (LinePos > -1) {
			if (const auto value = mmp::LongAt(LineText, LinePos + 7))
				InputOptions->Basis->SetNumGauss(*value);
		}

		LinePos = FindKeyWord(LineText, "POLAR", 5);
		if (LinePos > -1) {
			if (const auto word = mmp::WordAt(LineText, LinePos + 6))
				InputOptions->Basis->SetPolar(*word);
		}

		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "NDFUNC", 6);
		if (LinePos > -1) {
			if (const auto value = mmp::LongAt(LineText, LinePos + 7))
				InputOptions->Basis->SetNumDFuncs(*value);
		}

		LinePos = FindKeyWord(LineText, "DIFFSP", 6);
		if (LinePos > -1) {
			if (const auto word = mmp::WordAt(LineText, LinePos + 7))
				InputOptions->Basis->SetDiffuseSP(word->front() == 'T');
		}

		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "NPFUNC", 6);
		if (LinePos > -1) {
			if (const auto value = mmp::LongAt(LineText, LinePos + 7))
				InputOptions->Basis->SetNumPFuncs(*value);
		}

		LinePos = FindKeyWord(LineText, "DIFFS", 5);
		if (LinePos > -1) {
			if (const auto word = mmp::WordAt(LineText, LinePos + 6))
				InputOptions->Basis->SetDiffuseS(word->front() == 'T');
		}
	}
}
void MoleculeData::ReadControlOptions(BufferFile * Buffer) {
	char LineText[kMaxLineLength];
	FileOffset StartPos = Buffer->GetFilePos()+5;	//All keywords should be between these positions
	FileOffset EndPos = Buffer->FindBlankLine();
	if (!Buffer->LocateKeyWord("SCFTYP", 6, EndPos)) throw DataError();
	Buffer->GetLine(LineText);
	if (const auto word = mmp::WordAt(LineText, 7)) InputOptions->Control->SetSCFType(*word);
	// a -1 return means the SCFTyp was invalid, we'll continue, but there may be problems
	Buffer->SetFilePos(StartPos);

	if (Buffer->LocateKeyWord("RUNTYP", 6, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) InputOptions->Control->SetRunType(*word);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("EXETYP", 6, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) InputOptions->Control->SetExeType(*word);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("MPLEVL", 6, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 7)) InputOptions->Control->SetMPLevel(*value);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("CITYP", 5, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) InputOptions->Control->SetCIType(*word);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("CCTYP", 5, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) InputOptions->Control->SetCCType(*word);
		Buffer->SetFilePos(StartPos);
	}
	
	if (Buffer->LocateKeyWord("LOCAL", 5, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) InputOptions->Control->SetLocal(*word);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("MULT", 4, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 7))
			InputOptions->Control->SetMultiplicity(*value);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("ICHARG", 6, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 7)) InputOptions->Control->SetCharge(*value);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("MAXIT", 5, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 7)) InputOptions->Control->SetMaxIt(*value);
		Buffer->SetFilePos(StartPos);
	}

	bool foo = Buffer->LocateKeyWord("ECP", 3, EndPos);
	if (!foo) foo = Buffer->LocateKeyWord("PP  ", 4, EndPos);
	if (foo) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) InputOptions->Basis->SetECPPotential(*word);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("ISPHER", 6, EndPos)) {
		Buffer->GetLine(LineText);
		if (mmp::LongAt(LineText, 7) == 1) InputOptions->Control->UseSphericalHarmonics(true);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("NOSYM", 5, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 7))
			InputOptions->Data->SetUseSym((*value == 0));
		Buffer->SetFilePos(StartPos);
	}
	
	if (Buffer->LocateKeyWord("NORMF", 5, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 7))
			InputOptions->Control->SetNormF((*value != 0));
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("NORMP", 5, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 7))
			InputOptions->Control->SetNormP((*value != 0));
		Buffer->SetFilePos(StartPos);
	}
}
void SystemGroup::ReadSystemOptions(BufferFile * Buffer) {
	char	LineText[kMaxLineLength], token[kMaxLineLength];
	FileOffset StartPos = Buffer->GetFilePos();	//All keywords should be between these positions
	FileOffset EndPos = Buffer->FindBlankLine();

	if (Buffer->LocateKeyWord("MEMORY=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::DoubleAt(LineText, 7)) SetMemory(*value);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("MEMDDI=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::DoubleAt(LineText, 7)) SetMemDDI(*value);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("TIMLIM=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		double temp=0.0;
		const int items = sscanf(&(LineText[7]), "%lf%s", &temp, token);
		if ((items == 2) && (FindKeyWord(token, "SECONDS", 7) >= 0))
			temp /= 60.0;	//For some odd reason TIMLIM is printed in seconds...
		if (items >= 1) SetTimeLimit((long)temp);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("PARALL=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) {
			if (word->front() == 'F')
				SetParallel(false);
			else if (word->front() == 'T')
				SetParallel(true);
		}
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("BALTYP=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		const auto word = mmp::WordAt(LineText, 7);
		if (word && (FindKeyWord(word->c_str(), "LOOP", 4) >= 0)) SetBalanceType(true);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("COREFL=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto word = mmp::WordAt(LineText, 7)) {
			if (word->front() == 'F')
				SetCoreFlag(false);
			else if (word->front() == 'T')
				SetCoreFlag(true);
		}
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("KDIAG=", 6, EndPos)) {
		Buffer->GetLine(LineText);
		if (const auto value = mmp::LongAt(LineText, 6)) SetDiag(*value);
	}
}
