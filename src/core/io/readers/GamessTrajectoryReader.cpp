/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* GAMESS TRJ, IRC, DRC and global optimization reader.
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
#include "StringFormat.h"
#include "FileReader.h"
#include "Log.h"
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

/// The energy in the header line of an IRC point, just read from file; 0 if it has none.
double ReadIRCEnergy(BufferFile & file, const char * header) {
	const long at = FindKeyWord(header, "E=", 2);
	if (at < 0) return 0.0;
	const auto energy = mmp::DoubleAt(header, at + 2);
	if (!energy) mmp::RefuseLine(file, header, "expected the energy of the IRC point");
	return *energy;
}

/// Refuses the file if frame, a point of a log, has fewer atoms than the molecule.
void RequireAllAtoms(const Frame & frame, long expected, const std::string & point) {
	if (frame.GetNumAtoms() < expected)
		throw DataError(point + " has " + std::to_string(frame.GetNumAtoms()) + " of " +
						std::to_string(expected) + " atoms");
}

} // namespace

long FileReader::OpenGAMESSTRJ(BufferFile * Buffer, bool Append, long flip, float offset)
{
	TypeOfRun runType = TypeOfRun::InvalidRunType;
	char			LineText[kMaxLineLength+1];
	bool			FirstFrame = true;
	long IRCnSkip = Prefs->GetDRCSkip();
	long nSkip = 0;
	
	ProgressInd->ChangeText("Reading GAMESS trajectory file...");
	Frame * lFrame2 = MainData->cFrame;
	
	long NumAIAtoms=0, NumFragments=0, NumMDAtoms=0;
	//Determine the specific run type
	//the 1024 is arbitrary, but if it's not found in the first 1024 bytes it probably isn't there
	if (Buffer->LocateKeyWord("===== IRC DATA PACKET", 21, 1024)) {
		runType = TypeOfRun::IRCRun;
	} else if (Buffer->LocateKeyWord("===== DRC DATA PACKET", 21, 1024)) {
		runType = TypeOfRun::DRCRun;
	} else if (Buffer->LocateKeyWord("===== MD DATA PACKET", 20, 1024)) {
		runType = TypeOfRun::MolDynamics;
	} else if (Buffer->LocateKeyWord("ACCEPTED AT GLOBAL SEARCH POINT", 20, 1024)) {
		runType = TypeOfRun::GLOBOPRun;
		FileOffset start = Buffer->GetFilePos();
		FileOffset fragStart=0;
		if (Buffer->LocateKeyWord("COORDINATES OF FRAGMENT MULTIPOLE CENTERS", 40)) {
			fragStart = Buffer->GetFilePos();
		}
		FileOffset nextPoint = Buffer->GetFileLength();
		if (Buffer->LocateKeyWord("ACCEPTED AT GLOBAL SEARCH POINT", 20)) {
			nextPoint = Buffer->GetFilePos();
		}
		if (fragStart > 0) {	
			Buffer->SetFilePos(fragStart);
			while (Buffer->LocateKeyWord("FRAGNAME", 8, nextPoint)) {
				NumFragments++;
				Buffer->SkipnLines(1);
			}
		} else fragStart = nextPoint;
		Buffer->SetFilePos(start);
		NumAIAtoms = Buffer->GetNumLines(fragStart - start) - 5;//subtract off the header lines
	}
	if (!Append) { //set the runtype
		if (!MainData->InputOptions) MainData->InputOptions.reset(new InputData);
		if (runType != TypeOfRun::InvalidRunType)
			MainData->InputOptions->Control->SetRunType(runType);
	}
	Buffer->SetFilePos(0);
	std::vector<std::pair <std::string, int> > keywords;
	keywords.push_back(make_pair (std::string("DATA PACKET"), 1));
	keywords.push_back(make_pair (std::string("ACCEPTED AT GLOBAL SEARCH POINT"), 2));
	
	std::vector<std::pair <std::string, int> > AIkeywords;
	AIkeywords.push_back(make_pair (std::string("----- QM PARTICLE COORDINATES"), 1));
	AIkeywords.push_back(make_pair (std::string("COORDINATES OF ALL ATOMS ARE"), 2));

	std::vector<std::pair <std::string, int> > FragmentAtomsKeywords;
	FragmentAtomsKeywords.push_back(make_pair (std::string("----- EFP PARTICLE COORDINATES"), 1));
	FragmentAtomsKeywords.push_back(make_pair (std::string("COORDINATES OF FRAGMENT MULTIPOLE CENTERS"), 2));

	//search for the beginning of the information packet
	
	while (Buffer->LocateKeyWord(keywords) > -1) {
		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
		{ throw UserCancel();}
		//if this is an irc we could pull the point out of the header line
		if (runType == TypeOfRun::IRCRun) {
			Buffer->GetLine(LineText);
			long point=0;
			long pos = FindKeyWord(LineText, "FOR STEP", 8);
			if (pos >= 0) {
				point = mmp::LongAt(LineText, pos + 8).value_or(0);
			}
			lFrame2->IRCPt = point * flip;
		} else
			Buffer->SkipnLines(1);
		//search for the end of the packet?
		//first line give atom counts, nat=       3 nfrg=       1 nqmmm=       0
		Buffer->GetLine(LineText);
		if (nSkip >= IRCnSkip) {
			nSkip = 0;
			float xvalue=0.0;
			double totE=0.0;
			if (runType == TypeOfRun::GLOBOPRun) {
				Buffer->BackupnLines(2);	//Need the first line for GlobOp files
				Buffer->GetLine(LineText);
				ReadDoubleKeyword(LineText, "ENERGY", totE);
				long Pos = FindKeyWord(LineText, "POINT", 5);
				if (Pos >= 0) {
					xvalue = mmp::FloatAt(LineText, Pos + 5).value_or(0.0f);
				}
			} else {
				if (!ReadLongKeyword(LineText, "NAT", &NumAIAtoms))
					mmp::RefuseLine(*Buffer, LineText, "expected the ab initio atom count NAT");
				if (!ReadLongKeyword(LineText, "NFRG", &NumFragments))
					mmp::RefuseLine(*Buffer, LineText, "expected the fragment count NFRG");
				if (!ReadLongKeyword(LineText, "NQMMM", &NumMDAtoms))
					mmp::RefuseLine(*Buffer, LineText, "expected the MM atom count NQMMM");

				//second line is the x-axis and total energy, either ttotal or stotal
				//STOTAL=   1.49848 sqrt(amu)*bohr   tot. E=      -91.6219797490 Hartree
				Buffer->GetLine(LineText);
				if (runType == TypeOfRun::IRCRun) {
					if (!ReadFloatKeyword(LineText, "STOTAL", &xvalue)) {
						mmp::RefuseLine(*Buffer, LineText, "expected the path length STOTAL");
					}
				} else { //MD and DRC spell it TTOTAL
					if (!ReadFloatKeyword(LineText, "TTOTAL", &xvalue)) {
						mmp::RefuseLine(*Buffer, LineText, "expected the time TTOTAL");
					}
				}
				ReadDoubleKeyword(LineText, "TOT. E", totE);
			}

			xvalue *= flip;
			xvalue += offset;
			Frame * lFrame = NULL;
			if (!Append && FirstFrame) {	
				lFrame = MainData->GetFrame(0);
				lFrame->time = xvalue;
				FirstFrame = false;
			} else
				lFrame = MainData->LocateNewFrame(xvalue);
			if (lFrame) {
				lFrame->Energy = totE;
				// DRCs have an extra line with the kinetic and potential energies
				//POT. E=        -9.1287351998 kin. E=          .0016326701 Hartree
				if (runType == TypeOfRun::DRCRun) {
					//DRCs conserve energy so Tot E == Pot. E + kinetic E.
					//Thus only need to store two of them.
					Buffer->GetLine(LineText);
					double kinE;
					if (ReadDoubleKeyword(LineText, "KIN. E", kinE))
						lFrame->SetEnergy(kinE, TypeOfEnergy::KineticEnergy);
				} else if (runType == TypeOfRun::MolDynamics) {
					// MD runs have two extra lines for energies
					//POT. E=        -47726.960743 kcal/mol
					//kin. E=             7.015829  trans KE=   5.422237  rot KE=   1.593592 kcal/mol
					//Todo: For MD runs energy is not necessarily conserved so all energies could be stored
					//Don't have the infrastructure for that at the moment.
					Buffer->GetLine(LineText);
					Buffer->GetLine(LineText);
					double kinE;
					if (ReadDoubleKeyword(LineText, "KIN. E", kinE))
						lFrame->SetEnergy(kinE, TypeOfEnergy::KineticEnergy);
					else
						LogMessage("Unable to parse the kinetic energy while reading a molecular dynamics trajectory file. The file format may not be correct.");
				}

				//setup the frame for the antipated atom count
				if (!MainData->SetupFrameMemory(NumAIAtoms+NumFragments+NumMDAtoms, 0)) throw MemoryError();
				
				if (NumAIAtoms > 0) {
					switch (Buffer->LocateKeyWord(AIkeywords)) {
						case 1:
							Buffer->SkipnLines(1);
							mmp::ReadGamessAtoms(*Buffer, *lFrame, NumAIAtoms, 10,
												 MainData->MaxSize);
							break;
						case 2:
							Buffer->SkipnLines(3); //just skip the header lines
							mmp::ReadGamessAtoms(*Buffer, *lFrame, NumAIAtoms, 10,
												 MainData->MaxSize);
							break;
						default:
							throw DataError("the coordinates of the last point are missing");
					}
				}
				int fragkey;
				if ((NumFragments > 0)&&(fragkey = Buffer->LocateKeyWord(FragmentAtomsKeywords))) {
					if (fragkey == 1)
						Buffer->SkipnLines(1);
					else if (fragkey == 2)
						Buffer->SkipnLines(3);
					if (fragkey > 0) {
						mpAtom *atm;
						CPoint3D dst_locs[3];
						CPoint3D pos;
						long fstart;
						long match[3] = {0, 0, 0};
						CPoint3D src_locs[3];
						std::string labels[3];
						long fragNum, fragmentsfound=0;
						int i;
						CPoint3D new_pos;
						CPoint3D rot_pos;
						CPoint3D curr_pos;
						CPoint3D orig;
						Matrix4D vec2vec;
						CPoint3D src_vec;
						CPoint3D dst_vec;
						CPoint3D dst_vec2;
						CPoint3D dst_norm;
						CPoint3D mid_norm;
						CPoint3D mid_vec1, mid_vec2;
						float dot;
						char	token[kMaxLineLength+1];

						Buffer->GetLine(LineText);
						while (ReadStringKeyword(LineText, "FRAGNAME", token)) {
							if (!strcasecmp(token, "H2ORHF") || !strcasecmp(token, "H2ODFT")) {	//builtin EFP1 style is limited to H2O with known labels
								MainData->FragmentNames.push_back(std::string(token));
								fragNum = MainData->FragmentNames.size();
								int		AtomType;
								for (i=0; i<3; ++i) {
									AtomType = -1;
									Buffer->GetLine(LineText);
									//lines have format "label x, y, z"
									if (sscanf(LineText, "%s %f %f %f", token, &pos.x, &pos.y,
											   &pos.z) != 4)
										mmp::RefuseLine(
											*Buffer, LineText,
											"expected a fragment atom and its x, y and z");
									int c = 0;
									if ((token[0] == 'Z')||(token[0] == 'z')) c = 1;
									if (!strcasecmp(&(token[c]), "O1")) AtomType = 8;
									else if (!strcasecmp(&(token[c]), "H2")||!strcasecmp(&(token[c]), "H3")) AtomType = 1;
									if (AtomType > 0) {
										atm = lFrame->AddAtom(AtomType, pos);
										atm->SetFragmentNumber(fragNum);
									}
								}
							}
							
							// Custom fragment type.
							else {
								
								// Read the three atoms that setup the fragment.  These
								// should be in angstroms.
								MainData->FragmentNames.push_back(std::string(token));
								fragNum = MainData->FragmentNames.size();
								char label[kMaxLineLength];
								for (i = 0; i < 3; ++i) {
									Buffer->GetLine(LineText);
									if (sscanf(LineText, "%s %f %f %f", label, &(dst_locs[i].x),
											   &(dst_locs[i].y), &(dst_locs[i].z)) != 4)
										mmp::RefuseLine(
											*Buffer, LineText,
											"expected a fragment atom and its x, y and z");
									labels[i] = label;
									/* std::cout << "Line: " << Line << std::endl; */
									/* atm = lFrame->AddAtom(1, dst_locs[i]); */
									/* atm->SetFragmentNumber(fragNum); */
								}
								
								//The fragment definition must be either already in the local list or in 
								//the builder library. FindFragmentDef will find it either way.
								std::map<std::string, EFrag>::const_iterator frag;
								frag = FindFragmentDef(token);
								if (frag == MainData->efrags.end()) {
									throw DataError("the EFP2 fragment " + std::string(token) +
													" is not defined");
								}
								
								fstart = lFrame->GetNumAtoms();
								const std::vector<EFragAtom>& labeled_atoms = frag->second.GetAtoms();
								std::vector<EFragAtom>::const_iterator efrag_atom;
								
								for (efrag_atom = labeled_atoms.begin();
									 efrag_atom != labeled_atoms.end();
									 ++efrag_atom) {
									
									if (efrag_atom->GetLabel().compare(labels[0]) == 0) {
										match[0] = lFrame->GetNumAtoms();
										src_locs[0] = efrag_atom->GetCoords();
									} else if (efrag_atom->GetLabel().compare(labels[1]) == 0) {
										match[1] = lFrame->GetNumAtoms();
										src_locs[1] = efrag_atom->GetCoords();
									} else if (efrag_atom->GetLabel().compare(labels[2]) == 0) {
										match[2] = lFrame->GetNumAtoms();
										src_locs[2] = efrag_atom->GetCoords();
									}
									
									atm = lFrame->AddAtom(efrag_atom->GetAtomicNumber(),
														  efrag_atom->GetCoords());
									atm->SetFragmentNumber(fragNum);
								}
								
								// We first find a rotation that one will align a vector
								// in the fragment template to the corresponding vector in
								// the destination space.
								dst_vec = dst_locs[1] - dst_locs[0];
								Normalize3D(&dst_vec);
								
								src_vec = src_locs[1] - src_locs[0];
								Normalize3D(&src_vec);
								
								SetRotationMatrix(vec2vec, &src_vec, &dst_vec);
								
								// The common vector now serves as an axis of rotation.  We
								// need to rotate the fragment template plane so that it
								// coincides with the destination plane.  The angle of rotation
								// can be determined by the angle between the two planes'
								// normals.
								lFrame->GetAtomPosition(match[0], orig);
								Rotate3DOffset(vec2vec, src_locs[1] - orig, &mid_vec1);
								Rotate3DOffset(vec2vec, src_locs[2] - orig, &mid_vec2);
								UnitCrossProduct3D(&mid_vec1, &mid_vec2, &mid_norm);
								
								dst_vec2 = dst_locs[2] - dst_locs[0];
								UnitCrossProduct3D(&dst_vec, &dst_vec2, &dst_norm);
								
								Matrix4D tri2tri;
								dot = DotProduct3D(&mid_norm, &dst_norm);
								
								// Technically, the axis of rotation (the aligned vector)
								// might be facing a different direction than we think it
								// is. To be consistent, we instead use the axis that is
								// normal to both planes' normals. It points in the same
								// or opposite direction as dst_vec.
								CPoint3D axis;
								UnitCrossProduct3D(&mid_norm, &dst_norm, &axis);
								RotateAroundAxis(tri2tri, axis, acos(dot) * 180.0f / kPi);
								
								// We concatenate the two rotation matrices.
								Matrix4D transform;
								MultiplyMatrix(vec2vec, tri2tri, transform);
								
								// Okay, for each atom we added for this fragment instance,
								// we move all fragment atoms into destination space. We
								// translate to make the base fragment atom the origin and
								// then rotate to align the fragment with the destination
								// plane, and then translate by the base destination atom.
								for (long ifrag = fstart; ifrag < lFrame->GetNumAtoms(); ++ifrag) {
									lFrame->GetAtomPosition(ifrag, curr_pos);
									new_pos = curr_pos - orig;
									Rotate3DOffset(transform, new_pos, &rot_pos);
									new_pos = rot_pos + dst_locs[0];
									lFrame->SetAtomPosition(ifrag, new_pos);
								}
							}
							fragmentsfound++;
							if (fragmentsfound < NumFragments) {
								//gamess prints out all the coordinates, but we only read the first three
								//need to skip the rest to the start of the next fragment
								if (Buffer->LocateKeyWord("FRAGNAME", 8))
									Buffer->GetLine(LineText);
							}
						}
					}
					
				}
				if ((NumMDAtoms > 0)&&Buffer->LocateKeyWord("----- MM PARTICLE COORDINATES", 29)) {
					Buffer->SkipnLines(1);
				}

				if (Prefs->GetAutoBond())
					lFrame->SetBonds(Prefs, false, ProgressInd);
			}
		} else
			++ nSkip;
	}
	return 1;
}	
long FileReader::OpenGAMESSIRC(BufferFile * Buffer, bool Append, long flip, float offset)
{	long			LinePos, NumAtoms, point;
	float			Xpos;
	bool			KeyWordFound;
	char			LineText[kMaxLineLength+1];

	ProgressInd->ChangeText("Reading GAMESS IRC file...");
	Frame * lFrame = MainData->cFrame;
	long IRCnSkip = Prefs->GetDRCSkip();
	long nSkip = 0;

	if (!Append) {
		if (!Buffer->LocateKeyWord("IRC INFORMATION PACKET", 22) ||
			!Buffer->LocateKeyWord("POINT=", 6))
			throw DataError("the file has no IRC point");
		Buffer->GetLine(LineText);
		LinePos = 6;
		if (sscanf(&(LineText[LinePos]), "%ld", &point) != 1)
			mmp::RefuseLine(*Buffer, LineText, "expected the number of the IRC point");
		lFrame->IRCPt = (long) (flip*point + offset);
		LinePos = FindKeyWord(LineText, "STOTAL=", 7);
		if (LinePos < 0 || sscanf(&(LineText[LinePos+7]), "%f", &(lFrame->time)) != 1)
			mmp::RefuseLine(*Buffer, LineText, "expected the path length STOTAL");
		lFrame->time *= flip;
		lFrame->time += offset;
		lFrame->Energy = ReadIRCEnergy(*Buffer, LineText);
		Buffer->SkipnLines(1);	//skip "Coordinates (bohr)... label line

		FileOffset start = Buffer->GetFilePos();
		if (!Buffer->LocateKeyWord("MASS-WEIGHTED GRADIENT", 22))
			throw DataError("the first IRC point has no gradient after its atoms");
		FileOffset endpos = Buffer->GetFilePos();
		Buffer->SetFilePos(start);
		NumAtoms = Buffer->GetNumLines(endpos-start);
		
		if (!MainData->SetupFrameMemory(NumAtoms, 0)) throw MemoryError();

		mmp::ReadGamessAtoms(*Buffer, *lFrame, NumAtoms, 0, MainData->MaxSize);

		if (Prefs->GetAutoBond())
			lFrame->SetBonds(Prefs, false, ProgressInd);
	}
	NumAtoms = lFrame->GetNumAtoms();
	KeyWordFound = Buffer->LocateKeyWord("POINT=", 6);
	while (KeyWordFound) {
		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
			{ throw UserCancel();}
		Buffer->GetLine(LineText);
		if (nSkip >= IRCnSkip) {
			LinePos = 6;
			if (sscanf(&(LineText[LinePos]), "%ld", &point) != 1)
				mmp::RefuseLine(*Buffer, LineText, "expected the number of the IRC point");
			LinePos = FindKeyWord(LineText, "STOTAL=", 7);
			if (LinePos < 0 || sscanf(&(LineText[LinePos + 7]), "%f", &Xpos) != 1)
				mmp::RefuseLine(*Buffer, LineText, "expected the path length STOTAL");
			nSkip = 0;
			point *= flip;
			Xpos *= flip;
			Xpos += offset;
			lFrame = MainData->LocateNewFrame(Xpos);

			if (lFrame) {
				lFrame->IRCPt = point;
				lFrame->Energy = ReadIRCEnergy(*Buffer, LineText);
				Buffer->SkipnLines(1);	//skip "Coordinates (bohr)... label line

				ProgressInd->ChangeText(mmp::Format("Reading in IRC point %ld", point).c_str());

				if (!MainData->SetupFrameMemory(NumAtoms, 0)) throw MemoryError();

				mmp::ReadGamessAtoms(*Buffer, *lFrame, NumAtoms, 0, MainData->MaxSize);

				if (Prefs->GetAutoBond())
					lFrame->SetBonds(Prefs, false, ProgressInd);
			}
		} else
			++nSkip;
		KeyWordFound = Buffer->LocateKeyWord("POINT=", 6);
	}
	MainData->SelectFirstFrame();
	return 1;
}	/*OpenGAMESSIRC*/
long FileReader::OpenGAMESSIRCLog(BufferFile * Buffer, long flip, float offset,
		long NumOccAlpha, long NumOccBeta, long NumFragmentAtoms) {
	long			point, LinePos, NumBetaUHFOrbs=0;
	char			LineText[kMaxLineLength+1];
	float			Xpos;
	bool			LINEAR=false;

	ProgressInd->ChangeText("Reading GAMESS IRC log file...");
	Frame * lFrame = MainData->cFrame;
	long IRCnSkip = Prefs->GetDRCSkip();
	long nSkip = 0;

	long NumAtoms = lFrame->GetNumAtoms();
	long NumExpectedAtoms = NumAtoms;
	if (MainData->InputOptions->Control->GetSCFType() == GAMESS_SCFType::GAMESS_UHF)
		NumBetaUHFOrbs = NumOccBeta; //Only seperate Beta spin orbs for UHF wavefunctions
	const char * NextPointKeyword = "* NEXT POINT ON IRC FOUND *";
	bool KeyWordFound = Buffer->LocateKeyWord(NextPointKeyword, 27);
	if (!KeyWordFound) {	//search for the alternative keyword needed for pace=linear IRC's
		NextPointKeyword = "ON THE REACTION PATH";
		KeyWordFound = Buffer->LocateKeyWord(NextPointKeyword, 20);
		if (KeyWordFound) LINEAR=true;
	}
	while (KeyWordFound) {
		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
			{ throw UserCancel();}
		if (LINEAR) Buffer->BackupnLines(1);
		Buffer->SkipnLines(1);
		if (Buffer->LocateKeyWord("POINT", 5)) {
			Buffer->GetLine(LineText);
			LinePos = 6;
			if (sscanf(&(LineText[LinePos]), "%ld", &point) != 1)
				mmp::RefuseLine(*Buffer, LineText, "expected the number of the IRC point");
		} else break;
		if (Buffer->LocateKeyWord("STOTAL", 6)) {
			Buffer->GetLine(LineText);
			LinePos = 8;
			if (sscanf(&(LineText[LinePos]), "%f", &Xpos) != 1)
				mmp::RefuseLine(*Buffer, LineText, "expected the path length STOTAL");
		} else break;
		lFrame = NULL;
		if (nSkip >= IRCnSkip) {
			nSkip = 0;
			point *= flip;
			Xpos *= flip;
			Xpos += offset;
			lFrame = MainData->LocateNewFrame(Xpos);
			if (lFrame) {
				ProgressInd->ChangeText(mmp::Format("Reading in IRC point %ld", point).c_str());

				lFrame->IRCPt = point;
				if (Buffer->LocateKeyWord("ENERGY            =", 19)) {
					Buffer->GetLine(LineText);
					LinePos = 20;
					lFrame->Energy = mmp::DoubleAt(LineText, LinePos).value_or(0.0);
				}

				if (!Buffer->LocateKeyWord("COORDINATES OF ALL ATOMS", 24)) {
					//the run ended before it printed them
					MMP_LOG_WARNING("The last IRC point has no coordinates and is left out.");
					MainData->DeleteFrame();
					break;
				}
				Buffer->SkipnLines(3);

				MainData->SetupFrameMemory(NumAtoms, 0);

				ParseGLogLine(Buffer, lFrame, NumAtoms, 10, &(MainData->MaxSize));

				if ((NumFragmentAtoms <= 0)&&(NumExpectedAtoms > MainData->cFrame->GetNumAtoms()))
					NumFragmentAtoms = NumExpectedAtoms - MainData->cFrame->GetNumAtoms();
				if (NumFragmentAtoms > 0) {
					Buffer->BackupnLines(2);
					if (Buffer->LocateKeyWord("COORDINATES OF FRAGMENT MULTIPOLE CENTERS", 41)) {
						Buffer->SkipnLines(3);
						MainData->ReadFragmentCoordinates(Buffer, NumFragmentAtoms);
					}
				}
				RequireAllAtoms(*lFrame, NumExpectedAtoms, "IRC point " + std::to_string(point));
				if (Prefs->GetAutoBond())
					lFrame->SetBonds(Prefs, false, ProgressInd);
			}
		} else
			++ nSkip;
		FileOffset SavedPos = Buffer->GetFilePos();
		KeyWordFound = Buffer->LocateKeyWord(NextPointKeyword, 20);
		FileOffset NextPointPos = -1;
		if (KeyWordFound) NextPointPos = Buffer->GetFilePos();
		if (lFrame) {
				//Attempt to read in orbitals for this geometry
			if (MainData->Basis) {
				Buffer->SetFilePos(SavedPos);
				try {
					bool test = Buffer->LocateKeyWord("CONVERGED ORBITALS AT IRC POINT", 31, NextPointPos);
					if (test) {
							//skip over the line to the start of the orbital blocks
							//There is always a blank line before the orbs, but there may a '---' divider line after the key line just found
						if ((NextPointPos<0)||(NextPointPos>Buffer->GetFilePos())) {
							Buffer->SetFilePos(Buffer->FindBlankLine());
							Buffer->SkipnLines(1);
							ProgressInd->ChangeText("Reading eigenvectors");
							if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
								{ throw UserCancel();}
							lFrame->ParseGAMESSEigenVectors(
								Buffer, MainData->GetNumBasisFunctions(),
								MainData->GetNumBasisFunctions(), NumBetaUHFOrbs, NumOccAlpha,
								NumOccBeta,
								static_cast<TypeOfWavefunction>(
									EnumValue(MainData->InputOptions->Control->GetSCFType())),
								ProgressInd);
							//						if (MainData->InputOptions->Control->GetSCFType()==MCSCF)
							//							lFrame->ExchangeEigenVectors();
						} else Buffer->SetFilePos(SavedPos);
					}
	//				if (lFrame->Orbs) {
	//					lFrame->Orbs->NumOccupiedAlphaOrbs = NumOccAlpha;
	//					lFrame->Orbs->NumOccupiedBetaOrbs = NumOccBeta;
	//					if (lFrame->Orbs->EigenVectors)
	//						lFrame->Orbs->EigenVectors->OrbType = MainData->InputOptions->Control->GetSCFType();
	//				}
				}
				catch (const std::bad_alloc &) {
	//				if (lFrame->Orbs) delete lFrame->Orbs;
	//				lFrame->Orbs = NULL;
					MessageAlert("Insufficient memory to read in eigenvectors.");
				} catch (const MemoryError &) {
					//				if (lFrame->Orbs) delete lFrame->Orbs;
					//				lFrame->Orbs = NULL;
					MessageAlert("Insufficient memory to read in eigenvectors.");
				} catch (const DataError &) {
					MessageAlert("Error reading eigenvectors, orbitals skipped.");
	//				if (lFrame->Orbs) delete lFrame->Orbs;
	//				lFrame->Orbs = NULL;
				}
			}
			if (NextPointPos >= 0)
				Buffer->SetFilePos(NextPointPos);
		}
	}
	MainData->SelectFirstFrame();
	return 1;
}	/*OpenGAMESSIRCLog*/
long FileReader::OpenGAMESSDRC(BufferFile * Buffer, bool LogFile, bool Append,
			long flip, float offset) {

	bool			QPpresent, KeyWordFound, newQPformat=false;
	long			NumAtoms, Elength, nskip=0, LinePos, EStartPos;
	char			Etext[40], LineText[kMaxLineLength+1];
	float			tempfloat;
	double			PE, KE;

	ProgressInd->ChangeText("Reading GAMESS DRC file...");
	Frame * lFrame = MainData->cFrame;
	if (!Append) {
	}
	FileOffset FilePos = Buffer->GetFilePos();
	QPpresent = Buffer->LocateKeyWord("Q          P", 12);
	if (!QPpresent) newQPformat = Buffer->LocateKeyWord("Q              P", 16);
	Buffer->SetFilePos(FilePos);
		//test for Q P since there are two possible formats (Q P... include some mode information)
	if (QPpresent) {
		memcpy(Etext, "ENERGY         ENERGY       ENERGY", 34);
		Elength = 34;
		EStartPos = 41;
	} else if (newQPformat) {	//After Sep62001R5 the header changed a bit
		memcpy(Etext, "E         ENERGY         ENERGY", 31);
		Elength = 31;
		EStartPos = 41;
		QPpresent = true;
	} else {
		memcpy(Etext, "ENERGY        ENERGY          ENERGY", 36);
		Elength = 36;
		EStartPos = 12;
	}
	KeyWordFound = Buffer->LocateKeyWord(Etext, Elength);
	if (!KeyWordFound) throw DataError("the file has no DRC point");
	if (!Append) {
		Buffer->SkipnLines(1);
		Buffer->GetLine(LineText);
		const auto startTime = mmp::FloatAt(LineText, 0);
		if (!startTime) mmp::RefuseLine(*Buffer, LineText, "expected the time of the DRC point");
		lFrame->time = *startTime;
		lFrame->time *= flip;
		lFrame->time += offset;
		LinePos = EStartPos;
		if (sscanf(&(LineText[LinePos]), "%lf %lf %lf", &KE, &PE, &(lFrame->Energy)) != 3)
			mmp::RefuseLine(*Buffer, LineText, "expected the energies of the DRC point");
		lFrame->SetEnergy(KE, TypeOfEnergy::KineticEnergy);

		if (!Buffer->LocateKeyWord("VELOCITY", 8))
			throw DataError("the first DRC point has no coordinates");
		Buffer->SkipnLines(1);
		if (LogFile)
			Buffer->SkipnLines(1);
		FilePos = Buffer->GetFilePos();
		Buffer->LocateKeyWord("--------", 8);
		FileOffset endPos = Buffer->GetFilePos();
		Buffer->SetFilePos(FilePos);
		NumAtoms = Buffer->GetNumLines(endPos-FilePos)-1;
		if (NumAtoms <= 0) throw DataError("the first DRC point has no atoms");

		if (!MainData->SetupFrameMemory(NumAtoms, 0)) throw MemoryError();

		mmp::ReadGamessAtoms(*Buffer, *lFrame, NumAtoms, 2, MainData->MaxSize);

		if (Prefs->GetAutoBond())
			lFrame->SetBonds(Prefs, false, ProgressInd);

		KeyWordFound = Buffer->LocateKeyWord(Etext, Elength);
	}

	NumAtoms = lFrame->GetNumAtoms();
	long DRCnSkip = Prefs->GetDRCSkip();
	while (KeyWordFound) {
		Buffer->SkipnLines(1);
		if (nskip >= DRCnSkip) {
			if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
				{ throw UserCancel();}
			Buffer->GetLine(LineText);
			if (sscanf(LineText, "%f", &tempfloat) != 1)
				mmp::RefuseLine(*Buffer, LineText, "expected the time of the DRC point");
			double totalEnergy;
			LinePos = EStartPos;
			if (sscanf(&(LineText[LinePos]), "%lf %lf %lf", &KE, &PE, &totalEnergy) != 3)
				mmp::RefuseLine(*Buffer, LineText, "expected the energies of the DRC point");
			nskip = 0;
			tempfloat *= flip;
			tempfloat += offset;
			lFrame = MainData->LocateNewFrame(tempfloat);
			if (lFrame == NULL) {
				KeyWordFound = Buffer->LocateKeyWord(Etext, Elength);
				continue;
			}
			lFrame->Energy = totalEnergy;	//Don't worry about the PE since E-KE=PE
			lFrame->SetEnergy(KE, TypeOfEnergy::KineticEnergy);

			ProgressInd->ChangeText(mmp::Format("Reading DRC time = %f", tempfloat).c_str());

			if (!MainData->SetupFrameMemory(NumAtoms, 0)) throw MemoryError();

			if (!Buffer->LocateKeyWord("VELOCITY", 8))
				throw DataError("the last DRC point has no coordinates");
			Buffer->SkipnLines(1);
			if (LogFile)
				Buffer->SkipnLines(1);
			mmp::ReadGamessAtoms(*Buffer, *lFrame, NumAtoms, 2, MainData->MaxSize);

			if (Prefs->GetAutoBond())
				lFrame->SetBonds(Prefs, false, ProgressInd);
		} else
			++nskip;
		KeyWordFound = Buffer->LocateKeyWord(Etext, Elength);
	}

	for (long iframe=0; iframe<MainData->GetNumFrames(); ++iframe) {
		MainData->GetFrame(iframe)->IRCPt = iframe + 1;
	}
	MainData->SelectFirstFrame();
	return 1;
}	/*OpenGAMESSDRC*/

long FileReader::OpenGAMESSGlobOpLog(BufferFile * Buffer,
									 long NumOccAlpha, long NumOccBeta, long NumFragmentAtoms) {
	long			NumBetaUHFOrbs=0;
	char			LineText[kMaxLineLength+1];
	
	ProgressInd->ChangeText("Reading GAMESS GlobOp log file...");
	Frame * lFrame = MainData->cFrame;
	
	long NumAtoms = lFrame->GetNumAtoms();
	long NumExpectedAtoms = NumAtoms;
	MainData->SetCurrentFrame(MainData->GetNumFrames());
		//Setup a new frame for the initial geometry.
	lFrame = MainData->AddFrame(NumExpectedAtoms, lFrame->GetNumBonds());
	lFrame->IRCPt = MainData->GetCurrentFrame();
	lFrame->time = MainData->GetCurrentFrame();
	if (MainData->InputOptions->Control->GetSCFType() == GAMESS_SCFType::GAMESS_UHF)
		NumBetaUHFOrbs = NumOccBeta; //Only seperate Beta spin orbs for UHF wavefunctions

	// There appear to be two type of files, MCMIN=T|F. If true each accepted geometry is optimized
	// and the code should only grab the optimized coordinates and energies. If false then there is just
	// a single set of coordinates and energy.
	// If true look for "EQUILIBRIUM GEOMETRY LOCATED", grab the following coordinates and optionally, orbitals.
	// Both types end with an energy "ENERGY ACCEPTED AT POINT", probably best to use it.
	// It appears the globop frame is bracketed by "GEOMETRY NUMBER" and "ENERGY ACCEPTED", though not all
	// geometries are accepted.

	// Old GlobOp files lack the keywords, but current ones do have them under the heading of
	// ---- MONTE CARLO/SIMULATED ANNEALING OPTIONS -----
	
	enum GlobOpTags {
		GeomStart=0,
		NonOptGeometry,
		GeomEnd,
		GeomEnd2,
		OptGeometry,
		Orbitals,
		FailedOpt
	};

	std::vector<std::pair <std::string, int> > keywords;
	keywords.push_back(make_pair (std::string("GEOMETRY NUMBER"), (int) GeomStart));//old style
	keywords.push_back(make_pair (std::string("EVALUATE ENERGY AT NEW TRANSLATIONAL GEOMETRY"), (int) GeomStart));//new style
	keywords.push_back(make_pair (std::string("BEGINNING GEOMETRY SEARCH POINT NSERCH="), (int) NonOptGeometry));//new style
	keywords.push_back(make_pair (std::string("NUCLEAR COORDINATES FOR GLOBAL OPTIMIZATION POINT"), (int) NonOptGeometry));
	keywords.push_back(make_pair (std::string("ENERGY ACCEPTED AT POINT"), (int) GeomEnd));
	keywords.push_back(make_pair (std::string("ENERGY ACCEPTED AT GLOBAL SEARCH POINT"), (int) GeomEnd2));
	keywords.push_back(make_pair(std::string("EQUILIBRIUM GEOMETRY LOCATED"), (int) OptGeometry));
	keywords.push_back(make_pair(std::string("MOLECULAR ORBITALS"), (int) Orbitals));
	keywords.push_back(make_pair(std::string("FAILURE TO LOCATE STATIONARY POINT"), (int) FailedOpt));
	
	// In the old style there was a clear beginning and end of a search. In the new style it's a bit murkier.
	// The new style doesn't announce the end of an optimization until you are past the coordinates.
	
	int state = 1, kw;
	while (! Buffer->Eof()) {
		if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
		{ throw UserCancel();}
		if (-1 < (kw = Buffer->LocateKeyWord(keywords))) {
			switch (kw) {
				case GeomStart:	//start of a search point
					if (state == 0) {
						state = 1;
					} else {//found another start before finding the end of the previous geometry
						//The most likely reason is that the previous geometry was not accepted.
						//I could search for the rejection text, but this should do the trick.
						MainData->DeleteFrame();
						lFrame = MainData->GetCurrentFramePtr();
					}
					lFrame = MainData->AddFrame(NumExpectedAtoms, lFrame->GetNumBonds());
					lFrame->IRCPt = MainData->GetCurrentFrame();
					lFrame->time = MainData->GetCurrentFrame();
					Buffer->SkipnLines(1);
					break;
				case NonOptGeometry:	// set of coordinates, MCMIN=false, these coords seem to be in an odd format
					if (state == 1) {
						if (lFrame->GetNumAtoms() > 0) {
							MainData->DeleteFrame();
							lFrame = MainData->GetCurrentFramePtr();
							lFrame = MainData->AddFrame(NumExpectedAtoms, lFrame->GetNumBonds());
							lFrame->IRCPt = MainData->GetCurrentFrame();
							lFrame->time = MainData->GetCurrentFrame();
						}
						Buffer->SkipnLines(1);
						
						//The output is in the form of index_# atomic name x y z
						if ((NumAtoms-NumFragmentAtoms)>0) {
							bool done=false;
							int nextExpected=1;
							while (!done) {
								if (Buffer->GetLine(LineText) < 1) break;
								int index;
								CPoint3D position;
								unsigned char Label[kMaxLineLength];
								int items = sscanf(LineText, "%d %s %f%f%f", &index, Label, &(position.x),
												   &(position.y), &(position.z));
								if (items == 5) {
									const int atomtype = SetAtomType(Label);
									if ((index != nextExpected) || (atomtype < 1))
										mmp::RefuseLine(*Buffer, LineText,
														"expected atom " +
															std::to_string(nextExpected));
									lFrame->AddAtom(atomtype, position);
								} else {
									Buffer->BackupnLines(1);	//reset position and end
									break;
								}
								nextExpected ++;
							}
						}
						
						if ((NumFragmentAtoms <= 0)&&(NumExpectedAtoms > MainData->cFrame->GetNumAtoms()))
							NumFragmentAtoms = NumExpectedAtoms - MainData->cFrame->GetNumAtoms();
						if (NumFragmentAtoms > 0) {
							Buffer->BackupnLines(2);
							if (Buffer->LocateKeyWord("COORDINATES OF FRAGMENT MULTIPOLE CENTERS", 41)) {
								Buffer->SkipnLines(3);
								MainData->ReadFragmentCoordinates(Buffer, NumFragmentAtoms);
							}
						}
						if (Prefs->GetAutoBond())
							lFrame->SetBonds(Prefs, false, ProgressInd);
					} else {
						LogMessage("Unexpected set of coordinates! Skipping and attempting to continue");
						Buffer->SkipnLines(1);
					}
					break;
				case GeomEnd: // End of the search, read the energy and store the frame.
				case GeomEnd2:
					if (state == 0) {	// Found an end without a matching begining, skip
						LogMessage("Unexpected end of search point! Skipping and attempting to continue");
						Buffer->SkipnLines(1);
					} else {
						Buffer->GetLine(LineText);
						int geom = 0;
						int tokenLen = 25;
						if (kw == GeomEnd2) tokenLen = 38;
						int result = sscanf(&(LineText[tokenLen]), "%d IS %lf", &geom, &(lFrame->Energy));
						if (result != 2)
							LogMessage("Error parsing final energy for a geometry. Attempting to continue.");
						ProgressInd->ChangeText(mmp::Format("Completed parsing geometry %d", geom).c_str());
						state = 0;
					}
					break;
				case OptGeometry:	// Final optimized coordinates, parse and overwrite previous set
					if (state == 1) {
						if (!Buffer->LocateKeyWord("COORDINATES OF ALL ATOMS", 24)) break;
						Buffer->SkipnLines(3);

						ParseGLogLine(Buffer, lFrame, NumAtoms, 10, &(MainData->MaxSize));
						
						if ((NumFragmentAtoms <= 0)&&(NumExpectedAtoms > MainData->cFrame->GetNumAtoms()))
							NumFragmentAtoms = NumExpectedAtoms - MainData->cFrame->GetNumAtoms();
						if (NumFragmentAtoms > 0) {
							Buffer->BackupnLines(2);
							if (Buffer->LocateKeyWord("COORDINATES OF FRAGMENT MULTIPOLE CENTERS", 41)) {
								Buffer->SkipnLines(3);
								MainData->ReadFragmentCoordinates(Buffer, NumFragmentAtoms);
							}
						}
						if (Prefs->GetAutoBond())
							lFrame->SetBonds(Prefs, false, ProgressInd);
					} else Buffer->SkipnLines(1);
					break;
				case Orbitals: // Set of Orbitals
					//Attempt to read in orbitals for this geometry
					if (state == 1) {
						if (MainData->Basis) {
							try {
								//skip over the line to the start of the orbital blocks
								//There is always a blank line before the orbs, but there may a '---' divider line after the key line just found
								Buffer->SetFilePos(Buffer->FindBlankLine());
								Buffer->SkipnLines(1);
								ProgressInd->ChangeText("Reading eigenvectors");
								if (!ProgressInd->UpdateProgress(Buffer->PercentRead()))
								{ throw UserCancel();}
								lFrame->ParseGAMESSEigenVectors(
									Buffer, MainData->GetNumBasisFunctions(),
									MainData->GetNumBasisFunctions(), NumBetaUHFOrbs, NumOccAlpha,
									NumOccBeta,
									static_cast<TypeOfWavefunction>(
										EnumValue(MainData->InputOptions->Control->GetSCFType())),
									ProgressInd);
							}
							catch (const std::bad_alloc &) {
								MessageAlert("Insufficient memory to read in eigenvectors.");
							} catch (const MemoryError &) {
								MessageAlert("Insufficient memory to read in eigenvectors.");
							} catch (const DataError &) {
								MessageAlert("Error reading eigenvectors, orbitals skipped.");
							}
						}
					} else Buffer->SkipnLines(1);
					break;
				case FailedOpt:	//optimization failed. 
					if (state == 1) {
						MessageAlert(mmp::Format("Geometry optimization incomplete for frame %ld", MainData->GetNumFrames()-1).c_str());
						
						if (Buffer->LocateKeyWord("COORDINATES OF ALL ATOMS ARE (ANGS)", 35)) {
							Buffer->SkipnLines(3);
							ParseGLogLine(Buffer, lFrame, NumAtoms, 10, &(MainData->MaxSize));
							
							if ((NumFragmentAtoms <= 0)&&(NumExpectedAtoms > MainData->cFrame->GetNumAtoms()))
								NumFragmentAtoms = NumExpectedAtoms - MainData->cFrame->GetNumAtoms();
							if (NumFragmentAtoms > 0) {
								Buffer->BackupnLines(2);
								if (Buffer->LocateKeyWord("COORDINATES OF FRAGMENT MULTIPOLE CENTERS", 41)) {
									Buffer->SkipnLines(3);
									MainData->ReadFragmentCoordinates(Buffer, NumFragmentAtoms);
								}
							}
							if (Prefs->GetAutoBond())
								lFrame->SetBonds(Prefs, false, ProgressInd);
						}
					} else Buffer->SkipnLines(1);
					break;
			}
		} else break;
	}
	if (state == 1) MainData->DeleteFrame();	//started a frame without finding the end.
	MainData->SetCurrentFrame(1);
	MainData->DeleteFrame();	//Delete the initial frame that has only starting geometry
	return 1;
}	/*OpenGAMESSGlobOpLog*/

