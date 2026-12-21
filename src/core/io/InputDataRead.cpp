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
		char LineText[kMaxLineLength], token[kMaxLineLength];
		long LinePos, test;
	if (Buffer->LocateKeyWord("GBASIS", 6)) {
		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "GBASIS", 6) + 7;
		sscanf(&(LineText[LinePos]),"%s", token);
		InputOptions->Basis->SetBasis(token);

		LinePos = FindKeyWord(LineText, "IGAUSS", 6);
		if (LinePos > -1) {
			sscanf(&(LineText[LinePos+7]),"%ld", &test);
			InputOptions->Basis->SetNumGauss(test);
		}

		LinePos = FindKeyWord(LineText, "POLAR", 5);
		if (LinePos > -1) {
			sscanf(&(LineText[LinePos+6]),"%s", token);
			InputOptions->Basis->SetPolar(&(LineText[LinePos+6]));
		}

		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "NDFUNC", 6);
		if (LinePos > -1) {
			sscanf(&(LineText[LinePos+7]),"%ld", &test);
			InputOptions->Basis->SetNumDFuncs(test);
		}

		LinePos = FindKeyWord(LineText, "DIFFSP", 6);
		if (LinePos > -1) {
			sscanf(&(LineText[LinePos+7]),"%1s", token);
			InputOptions->Basis->SetDiffuseSP(token[0] == 'T');
		}

		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "NPFUNC", 6);
		if (LinePos > -1) {
			sscanf(&(LineText[LinePos+7]),"%ld", &test);
			InputOptions->Basis->SetNumPFuncs(test);
		}

		LinePos = FindKeyWord(LineText, "DIFFS", 5);
		if (LinePos > -1) {
			sscanf(&(LineText[LinePos+6]),"%1s", token);
			InputOptions->Basis->SetDiffuseS(token[0] == 'T');
		}
	}
}
void MoleculeData::ReadControlOptions(BufferFile * Buffer) {
		long	test;
		char	LineText[kMaxLineLength], token[kMaxLineLength];
	FileOffset StartPos = Buffer->GetFilePos()+5;	//All keywords should be between these positions
	FileOffset EndPos = Buffer->FindBlankLine();
	if (!Buffer->LocateKeyWord("SCFTYP", 6, EndPos)) throw DataError();
	Buffer->GetLine(LineText);
	sscanf(&(LineText[7]), "%s", token);
	test = InputOptions->Control->SetSCFType(token);
	// a -1 return means the SCFTyp was invalid, we'll continue, but there may be problems
	Buffer->SetFilePos(StartPos);

	if (Buffer->LocateKeyWord("RUNTYP", 6, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]), "%s", token);
		InputOptions->Control->SetRunType(token);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("EXETYP", 6, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]), "%s", token);
		InputOptions->Control->SetExeType(token);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("MPLEVL", 6, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		InputOptions->Control->SetMPLevel(test);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("CITYP", 5, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%s", token);
		InputOptions->Control->SetCIType(token);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("CCTYP", 5, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%s", token);
		InputOptions->Control->SetCCType(token);
		Buffer->SetFilePos(StartPos);
	}
	
	if (Buffer->LocateKeyWord("LOCAL", 5, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]), "%s", token);
		InputOptions->Control->SetLocal(token);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("MULT", 4, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		InputOptions->Control->SetMultiplicity(test);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("ICHARG", 6, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		InputOptions->Control->SetCharge(test);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("MAXIT", 5, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		InputOptions->Control->SetMaxIt(test);
		Buffer->SetFilePos(StartPos);
	}

	bool foo = Buffer->LocateKeyWord("ECP", 3, EndPos);
	if (!foo) foo = Buffer->LocateKeyWord("PP  ", 4, EndPos);
	if (foo) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%s", token);
		InputOptions->Basis->SetECPPotential(token);
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("ISPHER", 6, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		if (test == 1) InputOptions->Control->UseSphericalHarmonics(true);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("NOSYM", 5, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		InputOptions->Data->SetUseSym((test==0));
		Buffer->SetFilePos(StartPos);
	}
	
	if (Buffer->LocateKeyWord("NORMF", 5, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		InputOptions->Control->SetNormF((test!=0));
		Buffer->SetFilePos(StartPos);
	}

	if (Buffer->LocateKeyWord("NORMP", 5, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]),"%ld", &test);
		InputOptions->Control->SetNormP((test!=0));
		Buffer->SetFilePos(StartPos);
	}
}
void SystemGroup::ReadSystemOptions(BufferFile * Buffer) {
	char	LineText[kMaxLineLength], token[kMaxLineLength];
	FileOffset StartPos = Buffer->GetFilePos();	//All keywords should be between these positions
	FileOffset EndPos = Buffer->FindBlankLine();

	if (Buffer->LocateKeyWord("MEMORY=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		double temp=0.0;
		sscanf(&(LineText[7]), "%lf", &temp);
		SetMemory(temp);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("MEMDDI=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		double temp=0.0;
		sscanf(&(LineText[7]), "%lf", &temp);
		SetMemDDI(temp);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("TIMLIM=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		double temp=0.0;
		sscanf(&(LineText[7]), "%lf%s", &temp, token);
		if (FindKeyWord(token, "SECONDS", 7)>=0)
			temp /= 60.0;	//For some odd reason TIMLIM is printed in seconds...
		SetTimeLimit((long) temp);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("PARALL=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]), "%s", token);
		if (token[0]=='F') SetParallel(false);
		else if (token[0]=='T') SetParallel(true);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("BALTYP=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]), "%s", token);
		if (FindKeyWord(token, "LOOP", 4)>=0)
			SetBalanceType(true);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("COREFL=", 7, EndPos)) {
		Buffer->GetLine(LineText);
		sscanf(&(LineText[7]), "%s", token);
		if (token[0]=='F') SetCoreFlag(false);
		else if (token[0]=='T') SetCoreFlag(true);
		Buffer->SetFilePos(StartPos);
	}
	if (Buffer->LocateKeyWord("KDIAG=", 6, EndPos)) {
		Buffer->GetLine(LineText);
		int temp;
		sscanf(&(LineText[6]), "%d", &temp);
		SetDiag(temp);
	}
}
