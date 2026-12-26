/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* GAMESS log file reader.
	Moved out of Files.cpp without changes to the code. */

#include "Files.h"
#include "Globals.h"
#include "GlobalExceptions.h"
#include "Log.h"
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
#include "StringFormat.h"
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
#include <vector>

#if defined(WIN32)
#undef AddAtom
#endif


	//Local function definitions
bool ReadGVBOccupancy(BufferFile * Buffer, long NumPairOrbs, long MaxOrbs, float * Occupancy);

namespace {

/// The number of occupied MOs, the sum of the orbital counts in the header of GAMESS's
/// distinct row table, which starts at the current line. 0 if a count is missing.
long ReadDRTOccupiedOrbitals(BufferFile * Buffer) {
	char LineText[kMaxLineLength + 1];
	long nfzc = 0, ndoc = 0, nmcc = 0, naos = 0, nbos = 0, nalp = 0, nval = 0;
	Buffer->GetLine(LineText);
	bool good = sscanf(LineText, "NFZC= %ld NDOC= %ld", &nfzc, &ndoc) == 2;
	Buffer->GetLine(LineText);
	good = (sscanf(LineText, " NMCC= %ld NAOS= %ld", &nmcc, &naos) == 2) && good;
	Buffer->GetLine(LineText);
	good = (sscanf(LineText, " NBOS= %ld", &nbos) == 1) && good;
	Buffer->GetLine(LineText);
	good = (sscanf(LineText, " NALP= %ld", &nalp) == 1) && good;
	Buffer->GetLine(LineText);
	good = (sscanf(LineText, " NVAL= %ld", &nval) == 1) && good;
	if (!good) {
		LogMessage("Unable to read the orbital counts of the distinct row table.");
		return 0;
	}
	return nfzc + ndoc + nmcc + naos + nbos + nalp + nval;
}

} // namespace

long FileReader::OpenGAMESSlog(BufferFile *Buffer, bool Append, long flip, float offset) {
	Frame *			lpFrame;
	long test = 0, numlines = 0, OccupiedOrbCount = 0, NumFragmentAtoms = 0, NumOccAlpha = 0,
		 NumOccBeta = 0, NumBetaUHFOrbs = 0, LinePos, NumCoreOrbs = 0, NumOpenOrbs = 0,
		 NumGVBPairs = 0, ReadMP2Orbitals = 1;
	FileOffset	EnergyPos, NextFinalPos, SavedPos, StartPos;
	std::vector<float>	Occupancy;	//GVB orbital occupancies, empty until read
	bool			KeyWordFound, SIMOMM=false;
	char LineText[kMaxLineLength];
	BufferFile *	DatBuffer=NULL;

	ProgressInd->ChangeText("Reading GAMESS log file...");
	mmp::RequireFinishedGamessLog(*Buffer);
	Frame * lFrame = MainData->cFrame;

	EnergyPos = -1;
	NextFinalPos = -1;
		//First Skip over all of the input card lines, the lines are near the beginning of the file and one after another
	while (Buffer->LocateKeyWord("INPUT CARD>", 11, (Buffer->GetFilePos()+50000), false))
		Buffer->SkipnLines(1);
	FileOffset HeaderEndPos = Buffer->GetFilePos();	//We don't care about anything earlier than this pos.
//	Buffer->LocateKeyWord("RUN TITLE", 9);	//find and skip over run title since
//	Buffer->SkipnLines(3);					//it can contain any arbitrary text
//	if (Buffer->LocateKeyWord("FINAL", 5)) {//locate initial energy since all options are before it
//		EnergyPos = Buffer->GetFilePos();
//		Buffer->SetFilePos(HeaderEndPos);
//	}
	std::vector<std::pair <std::string, int> > OptKeywords; //search tokens for optimizations
	OptKeywords.push_back(make_pair (std::string("BEGINNING GEOMETRY SEARCH POINT"), 0));
	OptKeywords.push_back(make_pair (std::string("1NSERCH"), 1));
	
	if (Append) {
		Buffer->LocateKeyWord("RUN TITLE", 9);	//find and skip over run title since
		Buffer->SkipnLines(3);					//it can contain any arbitrary text
		if (Buffer->LocateFinalEnergy()) {//locate initial energy since all options are before it
			EnergyPos = Buffer->GetFilePos();
			Buffer->SetFilePos(HeaderEndPos);
		}
		if (!MainData->InputOptions) throw MemoryError();
			//Determine the number of occupied alpha and beta orbitals
		if (Buffer->LocateKeyWord("NUMBER OF OCCUPIED ORBITALS (ALPHA)", 35, EnergyPos)) {
			Buffer->GetLine(LineText);
			LinePos = FindKeyWord(LineText, "=", 1) + 1;
			NumOccAlpha = mmp::LongAt(LineText, LinePos).value_or(NumOccAlpha);
		}
		if (Buffer->LocateKeyWord("NUMBER OF OCCUPIED ORBITALS (BETA )", 35, EnergyPos)) {
			Buffer->GetLine(LineText);
			LinePos = FindKeyWord(LineText, "=", 1) + 1;
			NumOccBeta = mmp::LongAt(LineText, LinePos).value_or(NumOccBeta);
		}
		SavedPos = Buffer->GetFilePos();
			//Check for ECP/MCP type run which reduces the number of occupied orbitals
		if (Buffer->LocateKeyWord("CP RUN REMOVES", 14, EnergyPos)) {
			Buffer->GetLine(LineText);	//read in the number of electrons removed
			test = mmp::LongAt(LineText, 15).value_or(0) / 2;
			NumOccAlpha -= test;
			if (NumOccAlpha < 0) NumOccAlpha = 0;	//Oops!
			if (NumOccBeta) NumOccBeta -= test;
			if (NumOccBeta<0) NumOccBeta = 0;
			Buffer->SetFilePos(SavedPos);
		}
		if (MainData->InputOptions->Control->GetSCFType() ==
			GAMESS_SCFType::
				GAMESS_MCSCF) { //Calculate the # of occupied MOs by parsing the DRT info
			if (Buffer->LocateKeyWord("GUGA DISTINCT ROW TABLE", 23, EnergyPos)) {
				if (Buffer->LocateKeyWord("NFZC=", 5, EnergyPos))
					OccupiedOrbCount = ReadDRTOccupiedOrbitals(Buffer);
			}//GAMESS wasn't nice enough to punch out the # of occupied MO's
			if (!OccupiedOrbCount) OccupiedOrbCount = MainData->GetNumBasisFunctions();
			NumOccAlpha = OccupiedOrbCount;	//setup for localized orbs
		}
	//	test = MainData->InputOptions->Control->SetSCFType(&(LineText[LinePos]));
		if (MainData->InputOptions->Control->GetSCFType() == GAMESS_SCFType::GAMESS_UHF)
			NumBetaUHFOrbs = NumOccBeta;	//Only seperate Beta spin orbs for UHF wavefunctions
		else NumOccBeta = 0;
		if (TypeOfRun::IRCRun == MainData->InputOptions->Control->GetRunType())
			return this->OpenGAMESSIRCLog(Buffer, flip, offset, NumOccAlpha, NumOccBeta, NumFragmentAtoms);
		if (TypeOfRun::DRCRun == MainData->InputOptions->Control->GetRunType())
			return this->OpenGAMESSDRC(Buffer, true, Append, flip,offset);
		else
			lFrame = MainData->GetFrame(MainData->GetNumFrames() - 1);
		if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::GLOBOPRun)
			return OpenGAMESSGlobOpLog(Buffer, NumOccAlpha, NumOccBeta, NumFragmentAtoms);
	} else {
		MainData->InputOptions.reset(new InputData);
		enum {
			final=0,
			headerEnd,
			basisOptions,
			runTitle,
			pointGroup,
			QMMM,
			coords,
			EFRAG,
			basisSet,
			molCharge,
			multiplicity,
			occAlphaOrbs,
			occBetaOrbs,
			ECPoptions,
			gridDFT,
			gridFreeDFT,
			controlOptions,
			systemOptions,
			GVBOptions,
			abnormalTerm
		};
		std::vector<std::pair <std::string, int> > HeaderKeywords;
//		HeaderKeywords.push_back(make_pair (std::string("FINAL"), (int) final));
		HeaderKeywords.push_back(make_pair (std::string("DONE SETTING UP THE RUN"), (int) headerEnd));
		HeaderKeywords.push_back(make_pair (std::string("BASIS OPTIONS"), (int) basisOptions));
		HeaderKeywords.push_back(make_pair (std::string("RUN TITLE"), (int) runTitle));
		HeaderKeywords.push_back(make_pair (std::string("POINT GROUP"), (int) pointGroup));
		HeaderKeywords.push_back(make_pair (std::string("QMMM PROCEDURE IS ON"), (int) QMMM));
		HeaderKeywords.push_back(make_pair (std::string("COORDINATES (BOHR)"), (int) coords));
		HeaderKeywords.push_back(make_pair (std::string("READING $EFRAG GROUP"), (int) EFRAG));
		HeaderKeywords.push_back(make_pair (std::string("ATOMIC BASIS SET"), (int) basisSet));
		HeaderKeywords.push_back(make_pair (std::string("CHARGE OF MOLECULE"), (int) molCharge));
		HeaderKeywords.push_back(make_pair (std::string("MULTIPLICITY"), (int) multiplicity));
		HeaderKeywords.push_back(make_pair (std::string("NUMBER OF OCCUPIED ORBITALS (ALPHA)"), (int) occAlphaOrbs));
		HeaderKeywords.push_back(make_pair (std::string("NUMBER OF OCCUPIED ORBITALS (BETA )"), (int) occBetaOrbs));
		HeaderKeywords.push_back(make_pair (std::string("ECP POTENTIALS"), (int) ECPoptions));
		HeaderKeywords.push_back(make_pair (std::string("MODEL-POTENTIALS"), (int) ECPoptions));
		HeaderKeywords.push_back(make_pair (std::string("GRID-BASED DFT"), (int) gridDFT));
		HeaderKeywords.push_back(make_pair (std::string("MODEL-POTENTIALS"), (int) gridFreeDFT));
		HeaderKeywords.push_back(make_pair (std::string("CONTRL OPTIONS"), (int) controlOptions));
		HeaderKeywords.push_back(make_pair (std::string("JOB OPTIONS"), (int) controlOptions));
		HeaderKeywords.push_back(make_pair (std::string("SYSTEM OPTIONS"), (int) systemOptions));
		HeaderKeywords.push_back(make_pair (std::string("EXECUTION OF GAMESS TERMINATED -ABNORMALLY- AT"), (int) abnormalTerm));

		bool headerDone=false;
		bool controlOptionsFound = false;
		while (! Buffer->Eof() && ! headerDone) {
			if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
			{ throw UserCancel();}
			int kw;
			if (-1 < (kw = Buffer->LocateKeyWord(HeaderKeywords))) {
				FileOffset keywordPosition = Buffer->GetFilePos();
				switch (kw) {
					case final:
						headerDone = true;
						EnergyPos = Buffer->GetFilePos();
						break;
					case headerEnd:
						//Until recently this was printed out at the beginning of the header output - useless!
						//To account for that only consider this done if we've found the coordinates
						if (lFrame->GetNumAtoms() > 0) headerDone = true;
						Buffer->SkipnLines(1);
						break;
					case basisOptions:
	//					KeyWordFound = Buffer->LocateKeyWord("BASIS OPTIONS", 13, EnergyPos);
	//					if (KeyWordFound) {	//Read in the basis set information (for user reference)
							ProgressInd->ChangeText("Reading Basis information");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							MainData->ReadBasisOptions(Buffer);
	//					}
						break;
					case runTitle:
		//				if (Buffer->LocateKeyWord("RUN TITLE", 9, EnergyPos)) {	//Read the 1 line run label
							Buffer->SkipnLines(2);
							Buffer->GetLine(LineText);
							MainData->InputOptions->Data->SetTitle(LineText);
		//				}
						break;
					case pointGroup:
//						if (Buffer->LocateKeyWord("POINT GROUP", 11, EnergyPos)) {	//Setup molecular point group
							Buffer->GetLine(LineText);
							LinePos = FindKeyWord(LineText, "MOLECULE IS", 11);
							if (LinePos > -1) {
								if (const auto word = mmp::WordAt(LineText, LinePos + 12))
									MainData->InputOptions->Data->SetPointGroup(*word);
							}
							
							Buffer->GetLine(LineText);
							LinePos = FindKeyWord(LineText, "AXIS IS", 7);
							if (LinePos > -1) {
								if (const auto order = mmp::LongAt(LineText, LinePos + 8))
									MainData->InputOptions->Data->SetPointGroupOrder(*order);
							}
//						}
						break;
					case QMMM:
//						Buffer->SetFilePos(HeaderEndPos);
//						if (Buffer->LocateKeyWord("QMMM PROCEDURE IS ON", 20, EnergyPos)) {
							//If this is a simmom type run then switch to that routine since the format is
							//significantly different
							//			return (ParseSIMMOMLogFile(Buffer, EnergyPos));
							SIMOMM=true;
							ProgressInd->ChangeText("Reading Tinker Coordinates");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{throw UserCancel();}
							MainData->ParseTinkerCoordinates(Buffer);
							//The ab initio atoms will be added below
//						}
						break;
					case coords:
						//locate the input set of coordinates (present in every file)
	//					if (Buffer->LocateKeyWord("COORDINATES (BOHR)", 16, EnergyPos)) {	//first normal (ab initio) atoms
							ProgressInd->ChangeText("Reading Coordinates");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ AbortOpen("File open canceled by user"); return 0;}
							
							Buffer->SkipnLines(2);
							StartPos = Buffer->GetFilePos();
							test = Buffer->FindBlankLine() - StartPos;
							numlines = Buffer->GetNumLines(test);
							if (numlines > 0) {
								if (!MainData->SetupFrameMemory(numlines+lFrame->GetNumAtoms(), 0)) throw MemoryError();
							} else {
								throw DataError("the log has no atoms where its coordinates start");
							}
							mmp::ReadGamessAtoms(*Buffer, *lFrame, numlines, 0, MainData->MaxSize);
							//					}
							break;
					case EFRAG:
//						StartPos = Buffer->GetFilePos();		//next look for fragments
//						if (Buffer->LocateKeyWord("READING $EFRAG GROUP", 20, EnergyPos)) {	//ughh fragments!
							NumFragmentAtoms = MainData->ReadInitialFragmentCoords(Buffer);
//							Buffer->SetFilePos(StartPos);
//						}
						break;
					case basisSet:
						//Read in the atomic basis set (if present) and keep it in case we find MO vectors later
						//if it is not located and read in correctly MO vectors will also be skipped
	//					if (Buffer->LocateKeyWord("ATOMIC BASIS SET", 16, EnergyPos)) {
					{
							ProgressInd->ChangeText("Reading atomic basis set");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							try {
								MainData->ParseGAMESSBasisSet(Buffer);
								BasisSet * Basis = MainData->Basis.get();
								if (Basis && SIMOMM) {	//generate the nuclear charge array
									if (Basis->NuclearCharge[0] == -1) {
										if (MainData->cFrame->GetNumAtoms() == Basis->MapLength) {
											//for the purpose of the basis set, set the charge of mm atoms to 0
											for (long iatom=0; iatom<MainData->cFrame->GetNumAtoms(); ++iatom) {
												if (! MainData->cFrame->Atoms[iatom].IsSIMOMMAtom() )
													Basis->NuclearCharge[iatom] = MainData->cFrame->Atoms[iatom].GetNuclearCharge();
												else
													Basis->NuclearCharge[iatom] = 0;
											}
										}
									}
								}
							} catch (const MemoryError &) {
								MainData->Basis.reset();
								MessageAlert("Insufficient Memory to read the Basis Set.");
							} catch (const std::bad_alloc &) {
								MainData->Basis.reset();
								MessageAlert("Insufficient Memory to read the Basis Set.");
							} catch (const DataError &) {
								MessageAlert("An error occured while reading the basis set, basis set skipped.");
								MainData->Basis.reset();
							}
						}
						break;
					case molCharge:
						//Read in charge and multiplicity
//						if (Buffer->LocateKeyWord("CHARGE OF MOLECULE", 18, EnergyPos)) {
							Buffer->GetLine(LineText);
							LinePos = FindKeyWord(LineText, "=", 1) + 1;
							if (const auto value = mmp::LongAt(LineText, LinePos))
								MainData->InputOptions->Control->SetCharge(*value);
							//						}
							break;
					case multiplicity:
						//There are now two forms of this, "SPIN MULTIPLICITY" and "STATE MULTIPLICITY"
						//however, either should appear soon after the CHARGE.
//						if (Buffer->LocateKeyWord("MULTIPLICITY", 12, Buffer->GetFilePos()+100)) {
							Buffer->GetLine(LineText);
							LinePos = FindKeyWord(LineText, "=", 1) + 1;
							if (const auto value = mmp::LongAt(LineText, LinePos))
								MainData->InputOptions->Control->SetMultiplicity(*value);
							//						}
							break;
					case occAlphaOrbs:
						//Determine the number of occupied alpha and beta orbitals
//						if (Buffer->LocateKeyWord("NUMBER OF OCCUPIED ORBITALS (ALPHA)", 35, EnergyPos)) {
							Buffer->GetLine(LineText);
							LinePos = FindKeyWord(LineText, "=", 1) + 1;
							NumOccAlpha = mmp::LongAt(LineText, LinePos).value_or(NumOccAlpha);
							//						}
							break;
					case occBetaOrbs:
//						if (Buffer->LocateKeyWord("NUMBER OF OCCUPIED ORBITALS (BETA )", 35, EnergyPos)) {
							Buffer->GetLine(LineText);
							LinePos = FindKeyWord(LineText, "=", 1) + 1;
							NumOccBeta = mmp::LongAt(LineText, LinePos).value_or(NumOccBeta);
							//						}
							break;
					case ECPoptions:
//						SavedPos = Buffer->GetFilePos();
						//Check for ECP type run which reduces the number of occupied orbitals
//						if (Buffer->LocateKeyWord("ECP POTENTIALS", 14, EnergyPos)||
//							Buffer->LocateKeyWord("MODEL-POTENTIALS", 16, EnergyPos)) {
							test = MainData->ParseECPotentials(Buffer);
							test /= 2;
							NumOccAlpha -= test;
							if (NumOccAlpha < 0) NumOccAlpha = 0;	//Oops!
							if (NumOccBeta) NumOccBeta -= test;
							if (NumOccBeta<0) NumOccBeta = 0;
//							Buffer->SetFilePos(SavedPos);
//						}
						break;
					case gridDFT:
						//DFT options
	//					if (Buffer->LocateKeyWord("GRID-BASED DFT", 14, EnergyPos)) 
					{
							Buffer->SkipnLines(2);
							Buffer->GetLine(LineText);
							char DFTTYP[kMaxLineLength];
							if (ReadStringKeyword(LineText, "DFTTYP", DFTTYP)) {
								MainData->InputOptions->DFT.SetFunctional(DFTTYP);
								if (MainData->InputOptions->DFT.GetFunctional() > 0)
									MainData->InputOptions->Control->UseDFT(true);
								else
									LogMessage("Unknown DFTTYP detected, ignored.");
							}
					}
							break;
					case gridFreeDFT:
					//	 else if (Buffer->LocateKeyWord("GRID-FREE DFT", 13, EnergyPos)) 
					{
							Buffer->SkipnLines(2);
							Buffer->GetLine(LineText);
							char DFTTYP[kMaxLineLength];
							MainData->InputOptions->DFT.SetMethodGrid(false);
							if (ReadStringKeyword(LineText, "DFTTYP", DFTTYP)) {
								MainData->InputOptions->DFT.SetFunctional(DFTTYP);
								if (MainData->InputOptions->DFT.GetFunctional() > 0)
									MainData->InputOptions->Control->UseDFT(true);
								else
									LogMessage("Unknown DFTTYP detected, ignored.");
							}
						}
						break;
					case controlOptions:
						//Now read other Control options
//						if (!Buffer->LocateKeyWord("CONTRL OPTIONS", 14, EnergyPos)) {
//							// $CONTRL OPTIONS used to be JOB OPTIONS so check for it too
//							if (!Buffer->LocateKeyWord("JOB OPTIONS", 11, EnergyPos)) {
//								//Unable to locate the job options, perhaps the run terminated abnormally?
//								if (Buffer->LocateKeyWord("EXECUTION OF GAMESS TERMINATED -ABNORMALLY- AT", 46))
//									wxLogMessage(_("GAMESS terminated abnormally. Please check the log file for details."));
//								wxLogMessage(_("Unable to locate run options."));
//								return 0;
//							}
//						}
						MainData->ReadControlOptions(Buffer);
						controlOptionsFound = true;
						if (MainData->InputOptions->Control->GetSCFType() ==
							GAMESS_SCFType::GAMESS_GVB)
							HeaderKeywords.push_back(make_pair (std::string("ROHF-GVB INPUT PARAMETERS"), (int) GVBOptions));
						break;
					case systemOptions:
						//System group is immediately after the control group
			//			if (Buffer->LocateKeyWord("SYSTEM OPTIONS", 14, EnergyPos)) {
							MainData->InputOptions->System->ReadSystemOptions(Buffer);
			//			}
						break;
					case GVBOptions:
						Buffer->SkipnLines(3);
						Buffer->GetLine(LineText);
						if (sscanf(LineText, " NORB   =%ld NCO    =%ld", &test, &NumCoreOrbs) ==
							2) {
							MainData->InputOptions->SCF->SetGVBNumCoreOrbs(NumCoreOrbs);
							NumOccAlpha = test;
						} else
							LogMessage("Unable to read the GVB orbital counts.");
						Buffer->GetLine(LineText);
						if (sscanf(LineText, " NPAIR  =%ld NSETO  =%ld", &NumGVBPairs,
								   &NumOpenOrbs) == 2)
							MainData->InputOptions->SCF->SetGVBNumPairs(NumGVBPairs);
						else
							LogMessage("Unable to read the GVB pair counts.");
						if (NumOpenOrbs>0) {
							//If there are Open Shells we need to parse the degeneracy of each shell
							//This is a space separated list starting with NO =
							//In theory it could be more than a line, but that is highly unlikely
							Buffer->GetLine(LineText);
							int nchar = 0;
							if (sscanf(LineText, " NO   =%n", &nchar) == 0) {
								for (int ishell=0; ishell<NumOpenOrbs; ishell++) {
									int nchar2=0;
									long shellDeg;
									if (sscanf(&(LineText[nchar]), "%ld%n", &shellDeg, &nchar2) == 1) {
										nchar += nchar2;
										MainData->InputOptions->SCF->AddGVBOpenShellDeg(shellDeg);
									} else
										break;
								}
							}
							//Set this after reading in NO so no need to clear the NO array
							MainData->InputOptions->SCF->SetGVBNumOpenShells(NumOpenOrbs);
						}
						{
							Occupancy.assign(
								static_cast<size_t>(MainData->GetNumBasisFunctions()), 0.0f);
							//The counts come from the log and must stay within the occupancies
							bool countsFit = (NumCoreOrbs >= 0) &&
											 (NumCoreOrbs <= MainData->GetNumBasisFunctions());
							for (test = 0; countsFit && test < NumCoreOrbs; ++test)
								Occupancy[test] = 2.0f;
							if (countsFit &&
								NumOpenOrbs > 0) { //Parse the occupancies of the open shells
								if (Buffer->LocateKeyWord("F VECTOR (OCCUPANCIES)", 23)) {
									//Next find the first row indicating the doubly occupied orbitals
									Buffer->SkipnLines(1);
									bool foundPos=false;
									int lineCount=0;
									while (!foundPos) {
										Buffer->GetLine(LineText);
										if (mmp::LongAt(LineText, 0) ==
											1) { //If there are no cores then the first line is needed below.
											if (NumCoreOrbs<=0) {
												Buffer->BackupnLines(1);
											}
											foundPos = true;
										}
										lineCount++;
										if (lineCount > 10) {
											LogMessage("Warning: Unable to parse GVB F Vector Occupancies.");
											break;
										}
									}
									if (foundPos) {
										long iorb = NumCoreOrbs;
										for (long nShell=0; nShell<NumOpenOrbs; ++nShell) {
											Buffer->GetLine(LineText);
											float occTemp;
											if (sscanf(LineText, "%ld %f", &test, &occTemp) != 2) {
												LogMessage("Warning: Unable to parse GVB F Vector "
														   "Occupancies.");
												break;
											}
											for (long jj=0; jj<MainData->InputOptions->SCF->GetGVBOpenShellDeg(nShell); jj++) {
												if (iorb >= MainData->GetNumBasisFunctions()) {
													countsFit = false;
													break;
												}
												Occupancy[iorb] = occTemp * 2;	//occupancies are listed as % of orbital filled
												iorb++;
											}
										}
									}
								}
							}
							if (!countsFit) {
								LogMessage("Warning: GVB orbital counts do not fit the basis, "
										   "occupancies skipped.");
								Occupancy.clear();
							}
						}
	//					}
						break;
					case abnormalTerm:
					//		if (Buffer->LocateKeyWord("EXECUTION OF GAMESS TERMINATED -ABNORMALLY- AT", 46))
						LogMessage("GAMESS terminated abnormally. Please check the log file for details.");
						return 0;
						break;
				}
					//If still positioned at the keyword, must advance or there will be a loop.
				if (keywordPosition == Buffer->GetFilePos()) Buffer->SkipnLines(1);
			} else break;
		}
		if (lFrame->GetNumAtoms() <= 0) {	//initial coordinates not found! Abort!
			LogMessage("Unable to locate coordinates in the file.");
			throw DataError();
		}
		if (Prefs->GetAutoBond())
			lFrame->SetBonds(Prefs, false, ProgressInd);
		
		if (!controlOptionsFound) LogMessage("Unable to locate run options. Attempting to continue");
		
			//Now that the $control options are read in normalize the basis set (normf and normp are needed)
		if (MainData->Basis) MainData->Basis->Normalize(MainData->InputOptions->Control->GetNormP(),
			MainData->InputOptions->Control->GetNormF());
			//plot the rms gradient by default for run types: gradient, optimize, and sadpoint
		if ((MainData->InputOptions->Control->GetRunType() == TypeOfRun::OptimizeRun) ||
			//		(MainData->InputOptions->Control->GetRunType()==2)|| could add gradient, but output is different
			(MainData->InputOptions->Control->GetRunType() == TypeOfRun::SadPointRun)) {
			GraphOptions * lPOpts = Prefs->GetGraphOptions();
			EnergyOptions * lEOpts = Prefs->GetEnergyOptions();
			lEOpts->SetPlotOther(true);
			lPOpts->SetPlotRMSGradient(true);
		}
		if (MainData->InputOptions->Control->GetSCFType() == GAMESS_SCFType::GAMESS_UHF)
			//Only seperate Beta spin orbs for UHF wavefunctions
			NumBetaUHFOrbs = MainData->GetNumBasisFunctions();
		else if (MainData->InputOptions->Control->GetSCFType() != GAMESS_SCFType::GAMESS_ROHF)
			NumOccBeta = 0;

		if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::GLOBOPRun)
			return OpenGAMESSGlobOpLog(Buffer, NumOccAlpha, NumOccBeta, NumFragmentAtoms);

		HeaderEndPos = Buffer->GetFilePos();
		if (Buffer->LocateFinalEnergy()) {//locate initial energy
			EnergyPos = Buffer->GetFilePos();
			Buffer->SetFilePos(HeaderEndPos);
		}

		if (MainData->InputOptions->Control->GetSCFType() ==
			GAMESS_SCFType::
				GAMESS_MCSCF) { //Calculate the # of occupied MOs by parsing the DRT info
			FileOffset filePos = Buffer->GetFilePos();
			if (Buffer->LocateKeyWord("GUGA DISTINCT ROW TABLE", 23, EnergyPos)) {
				if (Buffer->LocateKeyWord("NFZC=", 5))
					OccupiedOrbCount = ReadDRTOccupiedOrbitals(Buffer);
			} else if ((Buffer->LocateKeyWord("AMES LABORATORY DETERMINANTAL FULL CI", 37,
					EnergyPos))||(Buffer->LocateKeyWord("DIRECT DETERMINANT ORMAS-CI INPUT SORTER", 40, EnergyPos))) {
				if (Buffer->LocateKeyWord("NUMBER OF OCCUPIED ORBITALS",27,800+Buffer->GetFilePos())) {
					Buffer->GetLine(LineText);
					if (sscanf(LineText + std::min<size_t>(30, strlen(LineText)), " = %ld",
							   &OccupiedOrbCount) != 1)
						LogMessage("Unable to read the number of occupied orbitals.");
				}
			}//GAMESS wasn't nice enough to punch out the # of occupied MO's
			if (!OccupiedOrbCount) OccupiedOrbCount = MainData->GetNumBasisFunctions();
			NumOccAlpha = OccupiedOrbCount;	//setup for localized orbs
			Buffer->SetFilePos(filePos);	//reset the file position
		}
		//Could read GUESS options here...
		//Look for the initial guess orbitals in case the user requested them
		if (MainData->GetNumBasisFunctions() > 0) {
			if (Buffer->LocateKeyWord("      INITIAL GUESS ORBITALS", 28, EnergyPos)) {
				lFrame->ParseGAMESSGuessVectors(Buffer, MainData->GetNumBasisFunctions(),
												static_cast<TypeOfWavefunction>(EnumValue(
													MainData->InputOptions->Control->GetSCFType())),
												ProgressInd);
			}
		}

	// Switch to DRC routine if neccessary
		if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::DRCRun) {
			lFrame->Atoms.clear();
			lFrame->Bonds.clear();
			return this->OpenGAMESSDRC(Buffer, true, Append, flip,offset);
		} else if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::IRCRun) {
			//Confirm that the first energy is before the start of the IRC
			if (Buffer->LocateKeyWord("JUMPING OFF SADDLE POINT ALONG THE IMAGINARY NORMAL MODE", 55)) {
				if (EnergyPos > Buffer->GetFilePos()) {
					return OpenGAMESSIRCLog(Buffer, flip, offset, NumOccAlpha, NumOccBeta, NumFragmentAtoms);
				}
			}
		} else if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::VSCFRun) {
			//Read in normal modes, if present
			if (Buffer->LocateKeyWord("NORMAL COORDINATE ANALYSIS", 25, EnergyPos)) 
				MainData->cFrame->ParseNormalModes(Buffer, ProgressInd, Prefs);
		}

		if (EnergyPos > 0) {
			Buffer->SetFilePos(EnergyPos);
			Buffer->GetLine(LineText);
			LinePos = FindKeyWord(LineText, "ENERGY", 6);
			if (LinePos > -1) {
				long k = sscanf(&(LineText[LinePos+10]), "%lf", &(lFrame->Energy));
				if (k == 0) {	//Crappy fragment output is different
					k = FindKeyWord(&(LineText[LinePos]), "=", 1);
					if (LinePos > -1)
						lFrame->Energy =
							mmp::DoubleAt(LineText, LinePos + k + 1).value_or(lFrame->Energy);
				}
				if (MainData->InputOptions->Control->GetMPLevel()) {	//MP2 run so look for MP2 energy
					StartPos = Buffer->GetFilePos();
					if (Buffer->LocateKeyWord("E(MP2)=", 7)) {
						Buffer->GetLine(LineText);
						if (const auto mpE = mmp::DoubleAt(LineText, 8))
							lFrame->Energies.push_back(EnergyValue(*mpE, TypeOfEnergy::PT2Energy));
					}
					Buffer->SetFilePos(StartPos);
				}
			}
				//Attempt to read in orbitals for first geometry
			SavedPos = Buffer->GetFilePos();
			NextFinalPos = -1;
			if (Buffer->LocateFinalEnergy()) NextFinalPos = Buffer->GetFilePos();
			Buffer->SetFilePos(SavedPos);
			if (MainData->Basis) {
				try {
					if (MainData->InputOptions->Control->GetSCFType() ==
						GAMESS_SCFType::GAMESS_MCSCF) {
						bool ReadOrbs = false;
						if (Buffer->LocateKeyWord("MCSCF NATURAL ORBITALS", 22, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("MCSCF OPTIMIZED ORBITALS", 24, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("-MCHF- NATURAL ORBITALS", 23, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("-MCHF- OPTIMIZED ORBITALS", 25, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos)) {
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							lFrame->ParseGAMESSEigenVectors(
								Buffer, MainData->GetNumBasisFunctions(),
								MainData->GetNumBasisFunctions(), 0, NumOccAlpha, NumOccBeta,
								static_cast<TypeOfWavefunction>(
									EnumValue(MainData->InputOptions->Control->GetSCFType())),
								ProgressInd);
							//					lFrame->ExchangeEigenVectors();
						}
						if (ReadOrbs)
							lFrame->ParseGAMESSMCSCFVectors(Buffer, MainData->GetNumBasisFunctions(),
								OccupiedOrbCount, ProgressInd);
					} else {
						if (MainData->InputOptions->Control->GetSCFType() ==
							GAMESS_SCFType::GAMESS_GVB) {
							if (Buffer->LocateKeyWord("PAIR INFORMATION", 16, NextFinalPos)) {
								ReadGVBOccupancy(Buffer, NumGVBPairs, MainData->GetNumBasisFunctions(),
									DataOrNull(Occupancy));
							}
						}
//						if (MainData->InputOptions->Control->GetCIType() == CI_CIS) {
//							//CIS output includes the EIGENVECTORS token
//							//I think the regular EIGENVECTORS would be before the CIS line???
//							long bp = Buffer->GetFilePos();
//							KeyWordFound = Buffer->LocateKeyWord("EIGENVECTORS", 12, NextFinalPos);
//							Buffer->BackupnLines(1);
//							if (Buffer->LocateKeyWord("CIS EIGENVALUES", 14, 80+Buffer->GetFilePos())) {
//								Buffer->SkipnLines(1);
//								KeyWordFound = Buffer->LocateKeyWord("EIGENVECTORS", 12, NextFinalPos);
//								if (!KeyWordFound) {
//									Buffer->SetFilePos(bp);
//									KeyWordFound = Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos);
//									Buffer->BackupnLines(1);
//									if (Buffer->LocateKeyWord("# MOLECULAR ORBITALS =", 22)) {
//										Buffer->SkipnLines(1);
//										KeyWordFound = Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos);
//										if (!KeyWordFound) Buffer->SetFilePos(bp);
//									}
//								}
//							}
//						} else {
							KeyWordFound = Buffer->LocateKeyWord("   EIGENVECTORS", 15, NextFinalPos);
							if (!KeyWordFound)
								KeyWordFound = Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos);
//						}
						if (KeyWordFound) {
								//skip over the line to the start of the orbital blocks
								//There is always a blank line before the orbs, but there may a '---' divider line after the key line just found
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos())) {
								Buffer->SetFilePos(Buffer->FindBlankLine());
								Buffer->SkipnLines(1);
								ProgressInd->ChangeText("Reading eigenvectors");
								if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
									{ AbortOpen("File open canceled by user"); return 0;}
								OrbitalRec * OrbSet = lFrame->ParseGAMESSEigenVectors(
									Buffer, MainData->GetNumBasisFunctions(),
									MainData->GetNumBasisFunctions(), NumBetaUHFOrbs, NumOccAlpha,
									NumOccBeta,
									static_cast<TypeOfWavefunction>(
										EnumValue(MainData->InputOptions->Control->GetSCFType())),
									ProgressInd);
								if ((MainData->InputOptions->Control->GetSCFType() ==
									 GAMESS_SCFType::GAMESS_GVB) &&
									(OrbSet != NULL)) {
									//Add the Occupancy vector for GVB wavefunctions
									if (!Occupancy.empty()) {
										OrbSet->SetOccupancy(DataOrNull(Occupancy),
															 MainData->GetNumBasisFunctions());
									} else {
										//No density without occupancies: mark none occupied
										OrbSet->SetOrbitalOccupancy(0, 0);
										LogMessage(
											"Warning: No GVB occupancies were read, none set.");
									}
								}
							} else Buffer->SetFilePos(SavedPos);
						}
					}
					if (MainData->InputOptions->Control->GetSCFType() ==
						GAMESS_SCFType::GAMESS_GVB) {
						KeyWordFound = Buffer->LocateKeyWord("GI ORBITALS", 11, NextFinalPos);
						if (KeyWordFound && ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))) {
							Buffer->SkipnLines(4);
							lFrame->ParseGVBGIOrbitals(Buffer, MainData->GetNumBasisFunctions(), NumGVBPairs, ProgressInd);
						}
					} else if (MainData->InputOptions->Control->GetSCFType() ==
							   GAMESS_SCFType::GAMESS_UHF) {
						if (Buffer->LocateKeyWord("UHF NATURAL ORBITALS AND OCCUPATION NUMBERS",
												  43, NextFinalPos)) {
							lFrame->ParseUHFNOs(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
						}
					}
					//			if (MainData->InputOptions->Control->GetSCFType() == GAMESS_TDDFT) {
					//I don't have the right control keywords yet. Possibilities are TDDFT=EXCITE in 
					//$CONTRL or TDPRP=.t. in $TDDFT
					if (Buffer->LocateKeyWord("TDDFT NATURAL ORBITALS",
											  23, NextFinalPos)) {
						lFrame->ParseTDDFTNOs(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
					}
					//			}
					if (MainData->InputOptions->Control->GetMPLevel()) {
						if (Buffer->LocateKeyWord("MP2 NATURAL ORBITAL OCCUPATION NUMBERS",
							38, NextFinalPos) && ReadMP2Orbitals) {
							lFrame->ReadMP2Vectors(Buffer, DatBuffer, MainData->GetNumBasisFunctions(),
								ProgressInd, &ReadMP2Orbitals);
						}
					}
					if (MainData->InputOptions->Control->GetCCType() != CCRunType::CC_None) {
						if (Buffer->LocateKeyWord("EOM-CC NATURAL ORBITALS",
												  23, NextFinalPos)) {
							lFrame->ParseGAMESSEOM_CC_Vectors(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
						}
					}
					if (MainData->InputOptions->Control->GetCIType() !=
						CIRunType::CI_None) { //Look for CI Natural orbitals
						//loop to add multiple CI NOs, one set for each eigenstate.
						//This would be the place to read in each eigenstate's energy
						if (MainData->InputOptions->Control->GetCIType() == CIRunType::CI_CIS) {
							//The spaces are important since the phrase appears elsewhere....
							if (Buffer->LocateKeyWord("      CIS NATURAL ORBITALS",
													  26, NextFinalPos)) {
								lFrame->ParseGAMESSCIVectors(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
							}
						} else {
							while (Buffer->LocateKeyWord("NATURAL ORBITALS IN ATOMIC ORBITAL BASIS",
													  40, NextFinalPos)) {
								lFrame->ParseGAMESSCIVectors(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
							}
						}
					}
				}
				catch (const std::bad_alloc &) {
					MessageAlert("Insufficient memory to read in eigenvectors.");
				} catch (const MemoryError &) {
					MessageAlert("Insufficient memory to read in eigenvectors.");
				} catch (const DataError &) {
					MessageAlert("Error reading eigenvectors, orbitals skipped.");
				}
			}
			//MRMP2 - Only energy is supported
			if ((MainData->InputOptions->Control->GetSCFType() == GAMESS_SCFType::GAMESS_MCSCF) &&
				(MainData->InputOptions->Control->GetMPLevel())) { //MP2 run so look for MP2 energy
				if (Buffer->LocateKeyWord("TOTAL MRPT2, E(MP2) 0TH + 1ST + 2ND ORDER ENERGY", 48)) {
					Buffer->GetLine(LineText);
					//This should be changed to MRMP2Energy, but that isn't recognized elsewhere currently
					if (const auto mpE = mmp::DoubleAt(LineText, 51))
						lFrame->Energies.push_back(EnergyValue(*mpE, TypeOfEnergy::PT2Energy));
				}
			}
			if (SIMOMM) {	//See if we have MM energies and new coords
				//could also grab the MM energy here
				if (Buffer->LocateKeyWord("QM+MM ENERGY (HARTREE):", 23)) {
					Buffer->GetLine(LineText);
					lFrame->Energy = mmp::DoubleAt(LineText, 23).value_or(lFrame->Energy);
				}
				//now update the coordinates with the new MM list
				Frame * preserve = MainData->cFrame;
				lFrame = MainData->AddFrame(MainData->cFrame->GetNumAtoms(),0);
				MainData->ParseTinkerCoordinates(Buffer);
				if (MainData->cFrame->GetNumAtoms() > 0) {
					//update the coordinates in the first frame; both frames must hold the atom
					long numToCopy = MainData->cFrame->GetNumAtoms();
					if (numToCopy > preserve->GetNumAtoms()) {
						LogMessage("The QM/MM coordinate list has more atoms than the frame, extra atoms ignored.");
						numToCopy = preserve->GetNumAtoms();
					}
					for (long iatom=0; iatom<numToCopy; ++iatom) {
						if (MainData->cFrame->Atoms[iatom].IsSIMOMMAtom()) {
							preserve->Atoms[iatom].Position.x = MainData->cFrame->Atoms[iatom].Position.x;
							preserve->Atoms[iatom].Position.y = MainData->cFrame->Atoms[iatom].Position.y;
							preserve->Atoms[iatom].Position.z = MainData->cFrame->Atoms[iatom].Position.z;
						}
					}
				}
				// delete off the temporary frame
				MainData->DeleteFrame();
				lFrame = preserve;
			}
				//look for gradient data
			if (Buffer->LocateKeyWord(OptKeywords) >= 0) {
				KeyWordFound = true;
				NextFinalPos = Buffer->GetFilePos();
				Buffer->SetFilePos(EnergyPos);
			}
			lFrame->ReadGradient(Buffer, NextFinalPos);
		} else if (NumFragmentAtoms > 0) {
			if (Buffer->LocateKeyWord("TOT. INTER. ENERGY", 18, NextFinalPos)) {
				Buffer->GetLine(LineText);
				LinePos = FindKeyWord(LineText, "=", 1);
				if (LinePos > -1) {
					lFrame->Energy = mmp::DoubleAt(LineText, LinePos + 1).value_or(lFrame->Energy);
				}
			}
		} else if (MainData->InputOptions->Control->GetCIType() != CIRunType::CI_None) {
			// If this is just a CI grab CI energy and orbitals
			if (Buffer->LocateKeyWord("CI EIGENSTATE", 13)) {
				Buffer->GetLine(LineText);
				lFrame->Energy = mmp::DoubleAt(LineText, 35).value_or(lFrame->Energy);
				while (Buffer->LocateKeyWord("NATURAL ORBITALS IN ATOMIC ORBITAL BASIS",
											 40, NextFinalPos)) {
					lFrame->ParseGAMESSCIVectors(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
				}
			}
		}
	// Switch to IRC routine if neccessary
		if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::IRCRun) {
			//If this is an MP2 run need to copy the MP2 energy to the total energy as the IRC
			//parsing routine only finds the single total energy
			if (MainData->InputOptions->Control->GetMPLevel()) {
				lFrame->SetEnergy(lFrame->GetEnergy(TypeOfEnergy::PT2Energy));
			}
			return this->OpenGAMESSIRCLog(Buffer, flip, offset, NumOccAlpha, NumOccBeta, NumFragmentAtoms);
		}
	}
	KeyWordFound = true;
//	if (SIMOMM) KeyWordFound = false;	//only grab a single geometry for SIMOMM
	double FrameEnergy = 0.0;
	double MP2FrameEnergy = 0.0; //of the point being read, 0 if it has none
	while (KeyWordFound) {
		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
			{ throw UserCancel();}
		KeyWordFound = false;
			//Advance to the start of the next geometry step BEGINNING GEOMETRY SEARCH POINT
			//If there isn't one then we are done with the geometries
		if (Buffer->LocateKeyWord(OptKeywords) < 0) break;
		StartPos = Buffer->GetFilePos();
		if (Buffer->LocateFinalEnergy()) {	//Search for final and energy on the same line
			Buffer->GetLine(LineText);				//since final also appears in LMO calcs.
			LinePos = FindKeyWord(LineText, "ENERGY", 6);
			if (LinePos > -1) {
				EnergyPos = Buffer->GetFilePos();
				KeyWordFound = true;
				long k = sscanf(&(LineText[LinePos+10]), "%lf", &FrameEnergy);
				if (k == 0) {	//Crappy fragment output is different
					k = FindKeyWord(&(LineText[LinePos]), "=", 1);
					if (LinePos > -1)
						FrameEnergy =
							mmp::DoubleAt(LineText, LinePos + k + 1).value_or(FrameEnergy);
				}
				MP2FrameEnergy = 0.0;
				if (MainData->InputOptions->Control->GetMPLevel()==2) {	//MP2 run so look for MP2 energy
					FileOffset temp = Buffer->GetFilePos();
					if (Buffer->LocateKeyWord("E(MP2)=", 7)) {
						Buffer->GetLine(LineText);
						MP2FrameEnergy = mmp::DoubleAt(LineText, 8).value_or(0.0);
					}
					Buffer->SetFilePos(temp);
				}
			} else Buffer->SetFilePos(StartPos);
		}
		if (!KeyWordFound && (NumFragmentAtoms > 0)) { //Look for old style fragment output
			if (Buffer->LocateKeyWord("TOT. INTER. ENERGY", 18)) {
				Buffer->GetLine(LineText);
				LinePos = FindKeyWord(LineText, "=", 1);
				if (LinePos > -1) {
					FrameEnergy = mmp::DoubleAt(LineText, LinePos + 1).value_or(FrameEnergy);
					KeyWordFound = true;
					EnergyPos = Buffer->GetFilePos();
				}
			}
		}
		if (!KeyWordFound) {	//This is a last resort in case normal GAMESS energies are missing
			if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::OptimizeRun) {
				if (Buffer->LocateKeyWord("  NSERCH=", 9)) {
					Buffer->GetLine(LineText);
					LinePos = FindKeyWord(LineText, "ENERGY=", 7);
					if (LinePos > -1)
						FrameEnergy = mmp::DoubleAt(LineText, LinePos + 7).value_or(FrameEnergy);
					KeyWordFound = true;
					EnergyPos = Buffer->GetFilePos();
				}
			}
		}

		if (KeyWordFound) {
				//Let the user know we are still making progress
			ProgressInd->ChangeText(mmp::Format("Reading Coordinates: frame %ld", MainData->GetNumFrames()).c_str());
			if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
				{ throw UserCancel();}
			EnergyPos = Buffer->GetFilePos();

			Buffer->SkipnLines(1);
			NextFinalPos = -1;
			if (lFrame->GetNumAtoms() - NumFragmentAtoms > 0) {
		//		if (NewStyleGeometryKeyWord&&Buffer->LocateKeyWord("BEGINNING GEOMETRY SEARCH POINT", 31)) {
				if (Buffer->LocateKeyWord(OptKeywords) >= 0) {
		//			KeyWordFound = true;
					NextFinalPos = Buffer->GetFilePos();
					//this doesn't seem to be needed and it messes up the last point in a numerical opt.
	//			} else {
	//				KeyWordFound = Buffer->LocateKeyWord("FINAL", 5);
				}
	//			if (KeyWordFound) NextFinalPos = Buffer->GetFilePos();
				Buffer->SetFilePos(EnergyPos);
			}
		// The output for optimizations was changed in 1/1998 to print all coordinates
		// at the top of an optimization step, but the older style is also still possible
		//Look for ab initio atoms first
			Buffer->SetFilePos(StartPos);	//reset pos to last frame to begin search
			if (Buffer->LocateKeyWord(OptKeywords) >= 0) {
				lpFrame = lFrame;
				lFrame = MainData->AddFrame(lpFrame->GetNumAtoms(),0);

				if (SIMOMM) {	//copy over the MM atoms so that they will be in the same order
					for (int iatom=0; iatom<lpFrame->GetNumAtoms(); ++iatom) {
						if (lpFrame->Atoms[iatom].IsSIMOMMAtom()) {
							//mark the atom just added; its index in lFrame is not iatom unless the MM atoms lead
							mpAtom * newAtom = lFrame->AddAtom(lpFrame->Atoms[iatom].Type,
											lpFrame->Atoms[iatom].Position);
							if (newAtom) newAtom->IsSIMOMMAtom(true);
						}
					}
				}
				
				try {
					if (lpFrame->GetNumAtoms()-NumFragmentAtoms > 0) {

						//Look for new style with all atoms at top of step first
						if (Buffer->LocateKeyWord("COORDINATES OF ALL ATOMS ARE (ANGS)", 35, EnergyPos)) {
							Buffer->SkipnLines(3);
							const long expected = lpFrame->GetNumAtoms() - NumFragmentAtoms;
							if (SIMOMM) //the MM atoms, in the frame already, may not be repeated
								ParseGLogLine(Buffer, lFrame, expected, 10, &(MainData->MaxSize));
							else
								mmp::ReadGamessAtoms(*Buffer, *lFrame, expected, 10,
													 MainData->MaxSize);
						} else if (Buffer->LocateKeyWord(" NSERCH", 7, NextFinalPos)) {
							//Otherwise look for the coordinates at the end of the
							//geometry step (pre 1998 style)
							FileOffset npos = Buffer->GetFilePos();
							Buffer->SkipnLines(9);
							const long expected = lpFrame->GetNumAtoms() - NumFragmentAtoms;
							test = ParseGLogLine(Buffer, lFrame, expected, 1, &(MainData->MaxSize));
							//none at all: the run ended before it printed them
							if (!SIMOMM && (test > 0) && (test < expected))
								throw DataError("a geometry of the optimization has " +
												std::to_string(test) + " of " +
												std::to_string(expected) + " atoms");
							Buffer->SetFilePos(npos);//reset position back to beginning of gradient data
						}
					}
					if (NumFragmentAtoms > 0) {
						FileOffset tempPos = Buffer->GetFilePos();
						Buffer->SetFilePos(StartPos);
						if (Buffer->LocateKeyWord(OptKeywords) >= 0) {
							if (Buffer->LocateKeyWord("COORDINATES OF FRAGMENT MULTIPOLE CENTERS", 41, NextFinalPos)) {
								Buffer->SkipnLines(3);
								MainData->ReadFragmentCoordinates(Buffer, NumFragmentAtoms);
							}
							Buffer->SetFilePos(tempPos);
						}
					}
					lFrame->ReadGradient(Buffer, NextFinalPos);
				} catch (const DataError &) {
					throw;
				} catch (...) { //Error occured while parsing coordinates, delete this frame
					MMP_LOG_CAUGHT(
						"reading the coordinates and gradient of a point, which is dropped");
					MainData->DeleteFrame();
					Buffer->SetFilePos(StartPos);
					break;
				}
			} else {
				Buffer->SetFilePos(StartPos);
				break;
			}	//Make sure we actually found the coordinates
			if (lFrame->GetNumAtoms()==0) {Buffer->SetFilePos(StartPos); break;}
			lFrame->Energy = FrameEnergy;
			if (MP2FrameEnergy != 0.0)
				lFrame->Energies.push_back(EnergyValue(MP2FrameEnergy, TypeOfEnergy::PT2Energy));
			lFrame->IRCPt = lpFrame->IRCPt + flip;
			lFrame->time = lpFrame->time + flip + offset;
			
			if (SIMOMM) {
				Buffer->SetFilePos(EnergyPos);
				//could also grab the MM energy here
				if (Buffer->LocateKeyWord("QM+MM ENERGY (HARTREE):", 23)) {
					Buffer->GetLine(LineText);
					FrameEnergy = mmp::DoubleAt(LineText, 23).value_or(FrameEnergy);
					lFrame->Energy = FrameEnergy;
				}
				//now update the coordinates with the new MM list
				Frame * preserve = MainData->cFrame;
				lFrame = MainData->AddFrame(MainData->cFrame->GetNumAtoms(),0);
				MainData->ParseTinkerCoordinates(Buffer);
				if (MainData->cFrame->GetNumAtoms() > 0) {
					//update the coordinates in the first frame; both frames must hold the atom
					long numToCopy = MainData->cFrame->GetNumAtoms();
					if (numToCopy > preserve->GetNumAtoms()) {
						LogMessage("The QM/MM coordinate list has more atoms than the frame, extra atoms ignored.");
						numToCopy = preserve->GetNumAtoms();
					}
					for (long iatom=0; iatom<numToCopy; ++iatom) {
						if (MainData->cFrame->Atoms[iatom].IsSIMOMMAtom()) {
							preserve->Atoms[iatom].Position.x = MainData->cFrame->Atoms[iatom].Position.x;
							preserve->Atoms[iatom].Position.y = MainData->cFrame->Atoms[iatom].Position.y;
							preserve->Atoms[iatom].Position.z = MainData->cFrame->Atoms[iatom].Position.z;
						}
					}
				}
				// delete off the temporary frame
				MainData->DeleteFrame();
				lFrame = preserve;
			}

			if (Prefs->GetAutoBond())
				lFrame->SetBonds(Prefs, false, ProgressInd);
//			NextFinalPos = -1;
			Buffer->SetFilePos(EnergyPos);
			SavedPos = Buffer->GetFilePos();
//			long SavedPos = Buffer->GetFilePos();
//			if (lFrame->GetNumAtoms() - NumFragmentAtoms > 0) {
//				KeyWordFound = Buffer->LocateKeyWord("FINAL", 5);
//				if (KeyWordFound) NextFinalPos = Buffer->GetFilePos();
//				Buffer->SetFilePos(SavedPos);
//			}
				//Attempt to read in orbitals for this geometry
			if (MainData->Basis) {
				Buffer->SetFilePos(EnergyPos);
				try {
					if (MainData->InputOptions->Control->GetSCFType() ==
						GAMESS_SCFType::GAMESS_MCSCF) {
						bool ReadOrbs = false;
						if (Buffer->LocateKeyWord("MCSCF NATURAL ORBITALS", 22, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("MCSCF OPTIMIZED ORBITALS", 24, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("-MCHF- NATURAL ORBITALS", 23, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("-MCHF- OPTIMIZED ORBITALS", 25, NextFinalPos)) {
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos()))
								ReadOrbs = true;
							else Buffer->SetFilePos(SavedPos);
						} else if (Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos)) {
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							lFrame->ParseGAMESSEigenVectors(
								Buffer, MainData->GetNumBasisFunctions(),
								MainData->GetNumBasisFunctions(), 0, NumOccAlpha, NumOccBeta,
								static_cast<TypeOfWavefunction>(
									EnumValue(MainData->InputOptions->Control->GetSCFType())),
								ProgressInd);
							//						lFrame->ExchangeEigenVectors();
						}
						if (ReadOrbs)
							lFrame->ParseGAMESSMCSCFVectors(Buffer, MainData->GetNumBasisFunctions(),
								OccupiedOrbCount, ProgressInd);
					} else {
						if (MainData->InputOptions->Control->GetSCFType() ==
							GAMESS_SCFType::GAMESS_GVB) {
							if (Buffer->LocateKeyWord("PAIR INFORMATION", 16, NextFinalPos)) {
								ReadGVBOccupancy(Buffer, NumGVBPairs, MainData->GetNumBasisFunctions(),
									DataOrNull(Occupancy));
							}
						}
						bool testForOrbs = false;
						if (MainData->InputOptions->Control->GetCIType() == CIRunType::CI_CIS) {
							//CIS output includes the EIGENVECTORS token
							//I think the regular EIGENVECTORS would be before the CIS line???
							FileOffset bp = Buffer->GetFilePos();
							testForOrbs = Buffer->LocateKeyWord("EIGENVECTORS", 12, NextFinalPos);
							Buffer->BackupnLines(1);
							if (Buffer->LocateKeyWord("CIS EIGENVALUES", 14, 80+Buffer->GetFilePos())) {
								Buffer->SkipnLines(1);
								testForOrbs = Buffer->LocateKeyWord("EIGENVECTORS", 12, NextFinalPos);
								if (!testForOrbs) {
									Buffer->SetFilePos(bp);
									testForOrbs = Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos);
									Buffer->BackupnLines(1);
									if (Buffer->LocateKeyWord("# MOLECULAR ORBITALS =", 22)) {
										Buffer->SkipnLines(1);
										testForOrbs = Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos);
										if (!testForOrbs) Buffer->SetFilePos(bp);
									}
								}
							}
						} else {
							testForOrbs = Buffer->LocateKeyWord("EIGENVECTORS", 12, NextFinalPos);
							if (!testForOrbs) {
								testForOrbs = Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos);
								//for a while GAMESS printed out MOLECULAR ORBITALS with the LZ analysis
								//so add a test to avoid that output
								if (testForOrbs) {
									Buffer->BackupnLines(0);
									Buffer->GetLine(LineText);
									LinePos = FindKeyWord(LineText, "LZ VALUE ANALYSIS", 16);
									if (LinePos > -1) {
										Buffer->SkipnLines(2);
										testForOrbs = Buffer->LocateKeyWord("MOLECULAR ORBITALS", 18, NextFinalPos);
									}
								}
							}
						}
						if (testForOrbs) {
								//skip over the line to the start of the orbital blocks
								//There is always a blank line before the orbs, but there may a '---' divider line after the key line just found
							if ((NextFinalPos<0)||(NextFinalPos>Buffer->GetFilePos())) {
								Buffer->SetFilePos(Buffer->FindBlankLine());
								Buffer->SkipnLines(1);
								ProgressInd->ChangeText("Reading eigenvectors");
								if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
									{throw UserCancel();}
								OrbitalRec * OrbSet = lFrame->ParseGAMESSEigenVectors(
									Buffer, MainData->GetNumBasisFunctions(),
									MainData->GetNumBasisFunctions(), NumBetaUHFOrbs, NumOccAlpha,
									NumOccBeta,
									static_cast<TypeOfWavefunction>(
										EnumValue(MainData->InputOptions->Control->GetSCFType())),
									ProgressInd);
								if ((MainData->InputOptions->Control->GetSCFType() ==
									 GAMESS_SCFType::GAMESS_GVB) &&
									(OrbSet != NULL)) {
									//Add the Occupancy vector for GVB wavefunctions
									if (!Occupancy.empty()) {
										OrbSet->SetOccupancy(DataOrNull(Occupancy),
															 MainData->GetNumBasisFunctions());
									} else {
										//No density without occupancies: mark none occupied
										OrbSet->SetOrbitalOccupancy(0, 0);
										LogMessage(
											"Warning: No GVB occupancies were read, none set.");
									}
								}
							} else Buffer->SetFilePos(SavedPos);
						}
					}
					// It doesn't appear that GVB orbitals are read in after the first set???
					// It appears that GAMESS only prints the GI orbitals on the first iteration
					if (MainData->InputOptions->Control->GetSCFType() ==
						GAMESS_SCFType::GAMESS_UHF) {
						if (Buffer->LocateKeyWord("UHF NATURAL ORBITALS AND OCCUPATION NUMBERS",
												  43, NextFinalPos)) {
							lFrame->ParseUHFNOs(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
						}
					}
		//			if (MainData->InputOptions->Control->GetSCFType() == GAMESS_TDDFT) {
					//I don't have the right control keywords yet. Possibilities are TDDFT=EXCITE in 
					//$CONTRL or TDPRP=.t. in $TDDFT
						if (Buffer->LocateKeyWord("TDDFT NATURAL ORBITALS",
												  23, NextFinalPos)) {
							lFrame->ParseTDDFTNOs(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
						}
		//			}
					if (MainData->InputOptions->Control->GetMPLevel()) {
						if (Buffer->LocateKeyWord("MP2 NATURAL ORBITAL OCCUPATION NUMBERS",
							38, NextFinalPos) && ReadMP2Orbitals) {
							lFrame->ReadMP2Vectors(Buffer, DatBuffer, MainData->GetNumBasisFunctions(),
								ProgressInd, &ReadMP2Orbitals);
						}
					}
					if (MainData->InputOptions->Control->GetCIType() !=
						CIRunType::CI_None) { //Look for CI Natural orbitals
						//loop to add multiple CI NOs, one set for each eigenstate.
						//This would be the place to read in each eigenstate's energy
						while (Buffer->LocateKeyWord("NATURAL ORBITALS IN ATOMIC ORBITAL BASIS",
													 40, NextFinalPos)) {
							lFrame->ParseGAMESSCIVectors(Buffer, MainData->GetNumBasisFunctions(), ProgressInd);
						}
					}
				}
				catch (const std::bad_alloc &) {
					MessageAlert("Insufficient memory to read in eigenvectors.");
				} catch (const MemoryError &) {
					MessageAlert("Insufficient memory to read in eigenvectors.");
				} catch (const DataError &) {
					MessageAlert("Error reading eigenvectors, orbitals skipped.");
				}
			}
		}
	}
		//Read in normal modes, if present
	MainData->cFrame->ParseNormalModes(Buffer, ProgressInd, Prefs);
	
	//I am not sure if tdhfx and localized orbitals can be mixed and if so which
	//would be last so this might should move later.
	//TDHF extended mode runs produce Raman Intensities in completely separate output
	if (MainData->InputOptions->Control->GetRunType() == TypeOfRun::TDHFXRun)
		MainData->cFrame->ParseTDHFXRaman(Buffer, ProgressInd);

//Look for localized orbitals which appear only at the end of a log file
	if (MainData->Basis) {
		try {
			enum {
				CASSCFDiabatic=0,
				FockLocalized,
				DensityMatrixLocalized,
				OrientedLocOrbs,
				NonorthogLocOrbs,
				PPASVDOrbs,
				LocalizedOrbitals,
				SVDExternalOrbs,
				SplitQALocOrbs,
				OrderedExternalLocOrbs
			};
			std::vector<std::pair <std::string, int> > LocOrbKeywords;
			if (MainData->InputOptions->Control->GetSCFType() == GAMESS_SCFType::GAMESS_MCSCF)
				LocOrbKeywords.push_back(make_pair (std::string("CAS-SCF DIABATIC MOLECULAR ORBITALS"), (int) CASSCFDiabatic));
			LocOrbKeywords.push_back(make_pair (std::string("FOCK OPERATOR FOR THE LOCALIZED ORBITALS"), (int) FockLocalized));
			if (MainData->InputOptions->Control->GetSCFType() == GAMESS_SCFType::GAMESS_MCSCF)
				LocOrbKeywords.push_back(make_pair (std::string("DENSITY MATRIX FOR THE LOCALIZED ORBITALS"), (int) DensityMatrixLocalized));
			LocOrbKeywords.push_back(make_pair (std::string("ORIENTED LOCALIZED ORBITALS"), (int) OrientedLocOrbs));
			LocOrbKeywords.push_back(make_pair (std::string("NONORTHOGONAL PPA SVD LOCALIZED ORBITALS"), (int) NonorthogLocOrbs));
			LocOrbKeywords.push_back(make_pair (std::string("PPA SVD LOCALIZED ORBITALS"), (int) PPASVDOrbs));
//			LocOrbKeywords.push_back(make_pair (std::string("SVD EXTERNAL LOCALIZED ORBITALS"), (int) SVDExternalOrbs));
			LocOrbKeywords.push_back(make_pair (std::string("SPLITQA LOCALIZED ORBITALS"), (int) SplitQALocOrbs));
			LocOrbKeywords.push_back(make_pair (std::string("ORDERED EXTERNAL LOCALIZED ORBITALS"), (int) OrderedExternalLocOrbs));
//Order is important, look for this last since it is a subset of some of the others
			LocOrbKeywords.push_back(make_pair (std::string("LOCALIZED ORBITALS"), (int) LocalizedOrbitals));
			
			while (! Buffer->Eof()) {
				int kw;
				if (-1 < (kw = Buffer->LocateKeyWord(LocOrbKeywords))) {
					FileOffset keywordPosition = Buffer->GetFilePos();
					OrbitalRec * OrbSet;
					switch (kw) {
						case CASSCFDiabatic:
							//MCSCF runs can potentially have diabatic orbitals at the end.
							if (MainData->InputOptions->Control->GetSCFType() ==
								GAMESS_SCFType::GAMESS_MCSCF) {
								lFrame->ParseGAMESSMCSCFDiabaticVectors(Buffer, MainData->GetNumBasisFunctions(),
																		OccupiedOrbCount, ProgressInd);
							}
							break;
						case FockLocalized:
							Buffer->SkipnLines(1);
							break;
						case OrientedLocOrbs:
							Buffer->SkipnLines(2);
							ProgressInd->ChangeText("Reading oriented localized orbitals");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
															 NumBetaUHFOrbs, ProgressInd, true);
							if (OrbSet != NULL) {
								OrbSet->setOrbitalWavefunctionType(static_cast<TypeOfWavefunction>(
									EnumValue(MainData->InputOptions->Control->GetSCFType())));
								if (MainData->InputOptions->Control->GetSCFType() !=
									GAMESS_SCFType::GAMESS_MCSCF) {
									OrbSet->SetOrbitalOccupancy(NumOccAlpha, NumOccBeta);
								}
							}
							break;
						case NonorthogLocOrbs:
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							ProgressInd->ChangeText("Reading Nonorthogonal PPA SVD localized orbitals");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
															 NumBetaUHFOrbs, ProgressInd, true);
							if (OrbSet != NULL)
								OrbSet->setOrbitalType(
									TypeOfOrbital::NonOrthogonalSVDLocalizedOrbital);
							break;
						case PPASVDOrbs:
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							ProgressInd->ChangeText("Reading PPA SVD localized orbitals");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
															 NumBetaUHFOrbs, ProgressInd, true);
							if (OrbSet != NULL)
								OrbSet->setOrbitalType(TypeOfOrbital::PPASVDLocalizedOrbital);
							break;
						case LocalizedOrbitals:
							Buffer->SkipnLines(2);
							ProgressInd->ChangeText("Reading localized orbitals");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
																		  NumBetaUHFOrbs, ProgressInd, false);
							if (OrbSet != NULL) {
								OrbSet->setOrbitalWavefunctionType(static_cast<TypeOfWavefunction>(
									EnumValue(MainData->InputOptions->Control->GetSCFType())));
								if (MainData->InputOptions->Control->GetSCFType() !=
									GAMESS_SCFType::GAMESS_MCSCF) {
									OrbSet->SetOrbitalOccupancy(NumOccAlpha, NumOccBeta);
								}
							}
							break;
						case SVDExternalOrbs:
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							ProgressInd->ChangeText("Reading SVD External localized orbitals");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
															 NumBetaUHFOrbs, ProgressInd, true);
							OrbSet->setOrbitalType(TypeOfOrbital::SVDExternalLocalizedOrbital);
							break;
						case SplitQALocOrbs:
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							ProgressInd->ChangeText("Reading SplitQA localized orbitals");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
															 NumBetaUHFOrbs, ProgressInd, true);
							if (OrbSet != NULL)
								OrbSet->setOrbitalType(
									TypeOfOrbital::SplitQAExternalLocalizedOrbital);
							break;
						case OrderedExternalLocOrbs:
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							ProgressInd->ChangeText("Reading Ordered External localized orbitals");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
							{ throw UserCancel();}
							OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
															 NumBetaUHFOrbs, ProgressInd, true);
							if (OrbSet != NULL)
								OrbSet->setOrbitalType(
									TypeOfOrbital::OrderedExternalLocalizedOrbital);
							break;
					}
					//If still positioned at the keyword, must advance or there will be a loop.
					if (keywordPosition == Buffer->GetFilePos()) Buffer->SkipnLines(1);
				} else break;
			}
				//MCSCF runs can potentially have diabatic orbitals at the end.
//			if (MainData->InputOptions->Control->GetSCFType()==GAMESS_MCSCF) {
//				if (Buffer->LocateKeyWord("CAS-SCF DIABATIC MOLECULAR ORBITALS", 34)) {
//					lFrame->ParseGAMESSMCSCFDiabaticVectors(Buffer, MainData->GetNumBasisFunctions(),
//												OccupiedOrbCount, ProgressInd);
//				}
//			}
				//GAMESS now punchs out the Fock operator for ruedenburg type localization
				//which I need to skip if it is present
//			if (Buffer->LocateKeyWord("FOCK OPERATOR FOR THE LOCALIZED ORBITALS",40))
//				Buffer->SkipnLines(1);
//			if (MainData->InputOptions->Control->GetSCFType()==GAMESS_MCSCF) {
					//skip over the density matrix (present in Ruedenburg MCSCF runs)
//				if (Buffer->LocateKeyWord("DENSITY MATRIX FOR THE LOCALIZED ORBITALS",41))
//					Buffer->SkipnLines(1);
//			}
//			KeyWordFound = Buffer->LocateKeyWord("LOCALIZED ORBITALS",18);
//			if (KeyWordFound) {
//				Buffer->SkipnLines(2);
//				ProgressInd->ChangeText("Reading localized orbitals");
//				if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
//					{ throw UserCancel();}
//				OrbitalRec * OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
//					NumBetaUHFOrbs, ProgressInd, false);
//				if (OrbSet != NULL) {
//					OrbSet->setOrbitalWavefunctionType((TypeOfWavefunction)MainData->InputOptions->Control->GetSCFType());
//					if (MainData->InputOptions->Control->GetSCFType() != GAMESS_MCSCF) {
//						OrbSet->SetOrbitalOccupancy(NumOccAlpha, NumOccBeta);
//					}
//				}
//				// There may also be oriented localized orbitals
//				KeyWordFound = Buffer->LocateKeyWord("ORIENTED LOCALIZED ORBITALS",27);
//				if (KeyWordFound) {
//					Buffer->SkipnLines(2);
//					ProgressInd->ChangeText("Reading oriented localized orbitals");
//					if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
//						{ throw UserCancel();}
//					OrbSet = lFrame->ParseGAMESSLMOs(Buffer, MainData->GetNumBasisFunctions(), MainData->GetNumBasisFunctions(),
//						NumBetaUHFOrbs, ProgressInd, true);
//					if (OrbSet != NULL) {
//						OrbSet->setOrbitalWavefunctionType((TypeOfWavefunction)MainData->InputOptions->Control->GetSCFType());
//						if (MainData->InputOptions->Control->GetSCFType() != GAMESS_MCSCF) {
//							OrbSet->SetOrbitalOccupancy(NumOccAlpha, NumOccBeta);
//						}
//					}
//				}
//			}
		}
		catch (const std::bad_alloc &) {
			MessageAlert("Insufficient memory to read in the localized orbitals.");
		} catch (const MemoryError &) {
			MessageAlert("Insufficient memory to read in the localized orbitals.");
		} catch (const DataError &) {
			MessageAlert("Error reading localized orbitals, local orbs. skipped.");
		}
	}
	if (DatBuffer) DatBuffer->CloseFile();
	MainData->SelectFirstFrame();
	if (MainData->InputOptions->Control->GetMPLevel()==2) {
		EnergyOptions * lOpts = Prefs->GetEnergyOptions();
		lOpts->SetPlotMPEnergy(true);
		lOpts->SetPlotEnergy(false);
	}
	if ((MainData->InputOptions->Control->GetRunType() == TypeOfRun::OptimizeRun) ||
		(MainData->InputOptions->Control->GetRunType() == TypeOfRun::SadPointRun)) {
		MainData->SetCurrentFrame(MainData->GetNumFrames());
	}
	return 1;
}	/*OpenGAMESSlog*/
bool ReadGVBOccupancy(BufferFile * Buffer, long NumPairs, long MaxOrbs, float * Occupancy) {
		char Line[kMaxLineLength];
		long	junk, Orb1, Orb2;
		float	junkf, Occ1, Occ2;
	if ((NumPairs <= 0)||(!Occupancy)) return false;	//no GVB pairs or no memory
	Buffer->SkipnLines(4);
	for (long i=0; i<NumPairs; ++i) {
		Buffer->GetLine(Line);
		if (sscanf(Line, "%ld %ld %ld %f %f %f %f", &junk, &Orb1, &Orb2, &junkf, &junkf, &Occ1,
				   &Occ2) != 7)
			return false;
		if ((Orb1<1)||(Orb1>MaxOrbs)||(Orb2<1)||(Orb2>MaxOrbs)) return false;//invalid orbital number
		Occupancy[Orb1 - 1] = Occ1;
		Occupancy[Orb2 - 1] = Occ2;
	}
	return true;
}
