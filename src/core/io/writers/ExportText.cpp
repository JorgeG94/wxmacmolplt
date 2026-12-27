/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Export writers (GAMESS $DATA, tabbed energies, frequencies, XYZ, MDL mol),
   moved out of the application's MolDisplayWin so the core can test them. */

#include "ExportWriters.h"
#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Gradient.h"
#include "Internals.h"
#include "BFiles.h"
#include "InputData.h"
#include "Prefs.h"
#include "ProgramInputDetail.h"
#include "StringFormat.h"
#include <algorithm>
#include <string>
#include <vector>

namespace mmp {

void WriteGamessData(BufferFile & out, MoleculeData & data, WinPrefs & prefs, bool allFrames) {
	BufferFile * Buffer = &out;
	MoleculeData * MainData = &data;
	WinPrefs * Prefs = &prefs;
	const bool AllFrames = allFrames;
	//Utilize the data group class to do all the real work
	InputData * lInputOptions = MainData->GetInputData();
	long basisTest = 1;
	if (lInputOptions->Basis) {
		if (lInputOptions->Basis->GetBasis() != 0) basisTest = 0;
	}
	if (!AllFrames) {
		lInputOptions->Data->WriteToFile(Buffer, MainData, Prefs, basisTest);
	} else {
		const long savedFrame = MainData->GetCurrentFrame();
		auto restoreFrame = [&]() {
			MainData->SetCurrentFrame(savedFrame);

			if ((lInputOptions->Data->GetCoordType() == CoordinateType::ZMTCoordType) ||
				(lInputOptions->Data->GetCoordType() == CoordinateType::ZMTMPCCoordType)) {
				//If we are using internals update their values after restoring the frame
				Internals * IntCoords = MainData->GetInternalCoordinates();
				MOPacInternals * mInts = NULL;
				if (IntCoords) mInts = IntCoords->GetMOPacStyle();
				if (mInts) {
					mInts->CartesiansToInternals(MainData);
				}
			}
		};
		try {
			MainData->SetCurrentFrame(1);
			for (int iframe = 0; iframe < MainData->GetNumFrames(); ++iframe) {
				Buffer->WriteLine(mmp::Format("! Frame # %d", iframe + 1), true);

				lInputOptions->Data->WriteToFile(Buffer, MainData, Prefs, basisTest);

				MainData->AdvanceFrame();
			}
		} catch (...) { // a write failed: put the molecule back, then report it
			restoreFrame();
			throw;
		}
		restoreFrame();
	}
	out.Flush();
}
void WriteTabbedEnergies(BufferFile & out, MoleculeData & data, WinPrefs & prefs, bool allFrames) {
	BufferFile * Buffer = &out;
	MoleculeData * MainData = &data;
	WinPrefs * Prefs = &prefs;
	const bool AllFrames = allFrames;
	std::string text;
	EnergyOptions * lEOpts = Prefs->GetEnergyOptions();
	GraphOptions * lPOpts = Prefs->GetGraphOptions();
	const long a1 = lPOpts->Get1stAtom();
	const long a2 = lPOpts->Get2ndAtom();
	const long a3 = lPOpts->Get3rdAtom();
	bool	PlotTE = lEOpts->PlotEnergy();
	bool	PlotMPE = lEOpts->PlotMPEnergy();
	bool PlotKE = lEOpts->PlotKEnergy();
	bool PlotPE = lEOpts->PlotPEnergy();

	Buffer->PutText("X Pos");
	if (PlotTE) Buffer->PutText("\tEnergy");
	if (PlotMPE) Buffer->PutText("\tMP2 Energy");
	if (PlotKE) Buffer->PutText("\tKinetic Energy");
	if (PlotPE) Buffer->PutText("\tPotential Energy");
	if (lPOpts->PlotRMSGradient()) Buffer->PutText("\tRMS Gradient");
	if (lPOpts->PlotMaxGradient()) Buffer->PutText("\tMax Gradient");
	if (lPOpts->PlotBondLength()) {
		text = mmp::Format("\tBond %ld-%ld", a1+1, a2+1);
		Buffer->PutText(text.c_str());
	}
	if (lPOpts->PlotBondAngle()) {
		text = mmp::Format("\tAngle %ld-%ld-%ld", a1+1, a2+1, a3+1);
		Buffer->PutText(text.c_str());
	}
	Buffer->WriteLine("", true);

	float	UnitFactor = 1.0f;
	if (lEOpts->GetDisplayUnits() == EnergyUnit::kKCalPerMole) UnitFactor = kHartreeTokCalPMol;
	long NumFrames = MainData->GetNumFrames();
	if (!AllFrames) NumFrames = 1;
	for (long i=0; i<NumFrames; ++i) {
		Frame * lFrame = AllFrames ? MainData->GetFrame(i) : MainData->GetCurrentFramePtr();
		text = mmp::Format("%f", lFrame->GetTime());
		Buffer->PutText(text.c_str());
		if (PlotTE) {
			text = mmp::Format("\t%f", (lFrame->GetEnergy()-lEOpts->GetY1Zero())*UnitFactor);
			Buffer->PutText(text.c_str());
		}
		if (PlotMPE) {
			text = mmp::Format("\t%f", (lFrame->GetMP2Energy()-lEOpts->GetY1Zero())*UnitFactor);
			Buffer->PutText(text.c_str());
		}
		if (PlotKE) {
			text = mmp::Format("\t%f", (lFrame->GetKineticEnergy()-lEOpts->GetY2Zero())*UnitFactor);
			Buffer->PutText(text.c_str());
		}
		if (PlotPE) {
			text = mmp::Format("\t%f", (lFrame->GetEnergy() - lFrame->GetKineticEnergy() - lEOpts->GetY1Zero())*UnitFactor);
			Buffer->PutText(text.c_str());
		}
		if (lPOpts->PlotRMSGradient()) {
			text = mmp::Format("\t%f", (lFrame->GetRMSGradient() - lEOpts->GetY2Zero()));
			Buffer->PutText(text.c_str());
		}
		if (lPOpts->PlotMaxGradient()) {
			text = mmp::Format("\t%f", (lFrame->GetMaxGradient() - lEOpts->GetY2Zero()));
			Buffer->PutText(text.c_str());
		}
		if (lPOpts->PlotBondLength()) {
				float bLength;
			if (lFrame->GetBondLength(a1, a2, &bLength)) {
				text = mmp::Format("\t%f", (bLength - lEOpts->GetY2Zero()));
				Buffer->PutText(text.c_str());
			} Buffer->PutText("\t");
		}
		if (lPOpts->PlotBondAngle()) {
				float bAngle;
			if (lFrame->GetBondAngle(a1, a2, a3, &bAngle)) {
				text = mmp::Format("\t%f", (bAngle - lEOpts->GetY2Zero()));
				Buffer->PutText(text.c_str());
			} Buffer->PutText("\t");
		}
		Buffer->WriteLine("", true);
	}
	out.Flush();
}
void WriteFrequencies(BufferFile & out, const MoleculeData & data) {
	BufferFile * Buffer = &out;
	const MoleculeData * MainData = &data;
	std::string text;
	const Frame * lFrame;
	lFrame = MainData->GetCurrentFramePtr();

	if (!lFrame->GetFrequencies()) return;

	bool haveInten = (lFrame->GetFrequencies()->Intensities.size() > 0);
	bool haveRaman = (lFrame->GetFrequencies()->RamanIntensity.size() > 0);

	Buffer->PutText("Frequency\tIntensity");
	if (haveRaman) Buffer->PutText("\tRaman Intensity");
	Buffer->WriteLine("", true);
	for (long i=0; i<lFrame->GetFrequencies()->GetNumModes(); ++i) {
		Buffer->PutText(lFrame->GetFrequencies()->GetFrequencyText(i).c_str());
		if (haveInten) {
			text = mmp::Format("\t%f", lFrame->GetFrequencies()->GetIntensity(i));
			Buffer->PutText(text.c_str());
		}
		if (haveRaman) {
			text = mmp::Format("\t%f", lFrame->GetFrequencies()->GetRamanIntensity(i));
			Buffer->PutText(text.c_str());
		}
		Buffer->WriteLine("", true);
	}
	out.Flush();
}
std::string XYZText(const Frame & frame, bool selectedOnly) {
	const mpAtom * atoms = frame.GetAtomData();
	const mpAtom * end = atoms + frame.GetNumAtoms();
	const long selected =
		std::count_if(atoms, end, [](const mpAtom & atom) { return atom.GetSelectState(); });
	const bool skipUnselected = selectedOnly && selected > 0;

	std::string text = mmp::Format("%ld\n\n", skipUnselected ? selected : frame.GetNumAtoms());
	for (const mpAtom * atom = atoms; atom != end; ++atom) {
		if (skipUnselected && !atom->GetSelectState()) continue;
		const char * symbol = input::ElementSymbol(atom->GetType());
		text += mmp::Format("%-2s  %13.8f  %13.8f  %13.8f\n", symbol ? symbol : "X",
							atom->Position.x, atom->Position.y, atom->Position.z);
	}
	return text;
}
void WriteXYZ(BufferFile & out, const MoleculeData & data, const WinPrefs & prefs,
			  bool allFrames, bool allModes, bool animateMode) {
	BufferFile * Buffer = &out;
	const MoleculeData * MainData = &data;
	const WinPrefs * Prefs = &prefs;
	const bool AllFrames = allFrames, AllModes = allModes, AnimateMode = animateMode;
	std::string text;

	const Frame * lFrame;
	lFrame = MainData->GetFrame(0);
	long NumFrames = MainData->GetNumFrames();
	if (!AllFrames) {
		lFrame = MainData->GetCurrentFramePtr();
		NumFrames = 1;
	}

	if (AnimateMode) {	//One geometry with all normal modes
		if (!lFrame->GetFrequencies()) return;
		const VibRec * lVibs = lFrame->GetFrequencies();
		const CPoint3D * lModes = lVibs->GetModeVectors(lVibs->CurrentMode, lFrame->GetNumAtoms());
		if (!lModes) return;
		const mpAtom * lAtoms = lFrame->GetAtomData();
		long i, iatm;
		std::vector<CPoint3D> ModeOffset(lFrame->GetNumAtoms());
		std::vector<CPoint3D> tempAtoms(lFrame->GetNumAtoms());
		float	VectorScale = Prefs->GetVectorScale();
		float offsetFactor = 1.0/40.0;
		for (iatm=0; iatm<(lFrame->GetNumAtoms()); ++iatm) {
			tempAtoms[iatm] = lAtoms[iatm].Position;
			ModeOffset[iatm] = lModes[iatm];
			ModeOffset[iatm] *= VectorScale;
		}
		for (i=0; i<20; ++i) {
			if ((i==5)||(i==15)) {
				offsetFactor *= -1.0f;
			}
			for (iatm=0; iatm<(lFrame->GetNumAtoms()); ++iatm) {
				tempAtoms[iatm].x += offsetFactor*(ModeOffset[iatm].x);
				tempAtoms[iatm].y += offsetFactor*(ModeOffset[iatm].y);
				tempAtoms[iatm].z += offsetFactor*(ModeOffset[iatm].z);
			}	//Now punch out the XYZ frame
			text = mmp::Format("%ld", lFrame->GetNumAtoms());
			Buffer->WriteLine(text, true);
			text = mmp::Format("Frequency %s Frame %ld",
							   lVibs->GetFrequencyText(lVibs->CurrentMode).c_str(), i + 1);
			Buffer->WriteLine(text, true);
			for (long j=0; j<lFrame->GetNumAtoms(); ++j) {
				const std::string Label = Prefs->GetAtomLabel(lAtoms[j].Type-1);
				text = mmp::Format("%s %.4f %.4f %.4f", Label.c_str(), tempAtoms[j].x,
					tempAtoms[j].y, tempAtoms[j].z);
				Buffer->PutText(text.c_str());
				const CPoint3D * lMode = &lModes[j];
				text = mmp::Format(" %.4f %.4f %.4f", lMode->x, lMode->y, lMode->z);
				Buffer->WriteLine(text, true);
			}
		}
	} else if (AllModes) {
		if (!lFrame->GetFrequencies()) return;
			const mpAtom * lAtoms = lFrame->GetAtomData();
		for (long i=0; i<lFrame->GetFrequencies()->GetNumModes(); ++i) {
			const CPoint3D * lModes =
				lFrame->GetFrequencies()->GetModeVectors(i, lFrame->GetNumAtoms());
			if (!lModes) continue;
			text = mmp::Format("%ld", lFrame->GetNumAtoms());
			Buffer->WriteLine(text, true);
			text =
				mmp::Format("Frequency %s", lFrame->GetFrequencies()->GetFrequencyText(i).c_str());
			Buffer->WriteLine(text, true);
			for (long j=0; j<lFrame->GetNumAtoms(); ++j) {
				const std::string Label = Prefs->GetAtomLabel(lAtoms[j].Type-1);
				text = mmp::Format("%s %.4f %.4f %.4f", Label.c_str(), lAtoms[j].Position.x,
					lAtoms[j].Position.y, lAtoms[j].Position.z);
				Buffer->PutText(text.c_str());
				const CPoint3D * lMode = &lModes[j];
				text = mmp::Format(" %.4f %.4f %.4f", lMode->x, lMode->y, lMode->z);
				Buffer->WriteLine(text, true);
			}
		}
	} else {	
		for (long i=0; i<NumFrames; ++i) {
				if (AllFrames) lFrame = MainData->GetFrame(i);
				const mpAtom * lAtoms = lFrame->GetAtomData();
			text = mmp::Format("%ld", lFrame->GetNumAtoms());
			Buffer->WriteLine(text, true);
			text = mmp::Format("%lf Frame %ld", lFrame->GetEnergy(), i+1);
			Buffer->WriteLine(text, true);
			for (long j=0; j<lFrame->GetNumAtoms(); ++j) {
				const std::string Label = Prefs->GetAtomLabel(lAtoms[j].GetType()-1);
				text = mmp::Format("%s %.4f %.4f %.4f", Label.c_str(), lAtoms[j].Position.x,
					lAtoms[j].Position.y, lAtoms[j].Position.z);
				Buffer->PutText(text.c_str());
				if (lFrame->GetFrequencies()) {	//There are normal modes with this frame so setup drawing parameters
					if (MainData->GetDrawMode()) {	//Are we supposed to show the normal mode?
						const VibRec * lVibs = lFrame->GetFrequencies();
						const CPoint3D * lModes =
							lVibs->GetModeVectors(lVibs->CurrentMode, lFrame->GetNumAtoms());
						if (lModes) {
							text = mmp::Format(" %.4f %.4f %.4f", lModes[j].x, lModes[j].y,
											   lModes[j].z);
							Buffer->PutText(text.c_str());
						}
					}
				}
				Buffer->WriteLine("", true);
			}
		}
	}
	out.Flush();
}
void WriteMDLMol(BufferFile & out, const MoleculeData & data, const WinPrefs & prefs) {
	BufferFile * Buffer = &out;
	const MoleculeData * MainData = &data;
	const WinPrefs * Prefs = &prefs;
	std::string Line;
	const Frame * lFrame = MainData->GetCurrentFramePtr();
		//The first line is the molecule name so copy out the current description
	if (MainData->GetDescription())
		Buffer->PutText(MainData->GetDescription());
	else if (MainData->HasInputData()) {
		const char * temp = MainData->FindInputData()->Data->GetTitle();
		if (temp) {
			Buffer->PutText(temp);
		}
	}
	Buffer->WriteLine("", true);
		//2nd line may contain various program data
	Buffer->PutText("  MacMolPlt                       ");
	if (lFrame->GetEnergy() != 0.0) {
		Line = mmp::Format("%12.5f", lFrame->GetEnergy());
		Buffer->PutText(Line.c_str());
	}
	Buffer->WriteLine("", true);	//finish off 2nd line and leave 3rd line blank
	Buffer->WriteLine("", true);
	Line = mmp::Format("%3ld%3ld  0  0  0  0  0  0  0  0  0 v2000",
		lFrame->GetNumAtoms(), lFrame->GetNumBonds());
	Buffer->WriteLine(Line, true);
		const mpAtom * lAtoms = lFrame->GetAtomData();
		long i;
	for (i=0; i<lFrame->GetNumAtoms(); ++i) {
		const std::string Label = Prefs->GetAtomLabel(lAtoms[i].GetType()-1);
		Line = mmp::Format("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0",
			lAtoms[i].Position.x, lAtoms[i].Position.y,
			lAtoms[i].Position.z, Label.c_str());
		Buffer->WriteLine(Line, true);
	}
	if (lFrame->GetNumBonds() > 0) {
		const Bond * lBonds = lFrame->GetBondData();
		for (i=0; i<lFrame->GetNumBonds(); ++i) {
			int type = EnumValue(lBonds[i].Order);
			if (type>3 || type<=0) type = 1;
			Line = mmp::Format("%3ld%3ld%3d  0  0  0  0", lBonds[i].Atom1+1,
				lBonds[i].Atom2+1, type);
			Buffer->WriteLine(Line, true);
		}
	}
		//Final line needs to be end line to terminate properties block
	Buffer->WriteLine("M  END", true);
	out.Flush();
}

}	// namespace mmp
