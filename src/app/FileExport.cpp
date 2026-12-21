/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Export of the current molecule to other formats (GAMESS $DATA, tabbed
   energies, frequencies, XYZ, MDL mol, VRML, POV-Ray) and import of 2D/3D
   surface grids chosen with a file dialog. Split from Files.cpp: these are
   UI operations, the readers in Files.cpp are part of the core library.
*/

#include <vector>
#include "Globals.h"
#include "mmp_gl.h"
#include "WxCoreConvert.h"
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
#include "MolDisplayWin.h"
#include "InputData.h"
#include "Prefs.h"
#include "StringFormat.h"
#include <string.h>
#include <string>
#include <stdio.h>
#include <algorithm>

extern WinPrefs * gPreferences;

/**
 Output the coordinates in gamess input format ($DATA and $EFRAG group).
 If AllFrames then a series of $DATA groups will be output for the user to divide as needed.
 @param Buffer A buffer to write the text to.
 @param AllFrames Should the data for all frames be included or just the current frame?
 */
void MolDisplayWin::ExportGAMESS(BufferFile * Buffer, bool AllFrames) {
	//Utilize the data group class to do all the real work
	InputData * lInputOptions = MainData->GetInputData();
	long basisTest = 1;
	if (lInputOptions->Basis) {
		if (lInputOptions->Basis->GetBasis() != 0) basisTest = 0;
	}
	if (!AllFrames) {
		lInputOptions->Data->WriteToFile(Buffer, MainData, Prefs, basisTest);
	} else {
		long savedFrame	= MainData->GetCurrentFrame();
		MainData->SetCurrentFrame(1);
		for (int iframe=0; iframe<MainData->GetNumFrames(); ++iframe) {
			Buffer->WriteLine(mmp::Format("! Frame # %d", iframe+1), true);

			lInputOptions->Data->WriteToFile(Buffer, MainData, Prefs, basisTest);
			
			MainData->AdvanceFrame();
		}
		MainData->SetCurrentFrame(1);
		MainData->SetCurrentFrame(savedFrame);

		if ((lInputOptions->Data->GetCoordType() == ZMTCoordType)||
			(lInputOptions->Data->GetCoordType() == ZMTMPCCoordType)) {
			//If we are using internals update their values after restoring the frame
			Internals * IntCoords = MainData->GetInternalCoordinates();
			MOPacInternals * mInts = NULL;
			if (IntCoords)
				mInts = IntCoords->GetMOPacStyle();
			if (mInts) {
				mInts->CartesiansToInternals(MainData);
			}
		}
	}
}
void MolDisplayWin::WriteTabbedEnergies(BufferFile * Buffer, bool AllFrames) {
	std::string text;
	long	a1, a2, a3;

	EnergyOptions * lEOpts = Prefs->GetEnergyOptions();
	GraphOptions * lPOpts = Prefs->GetGraphOptions();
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
		a1 = lPOpts->Get1stAtom();
		a2 = lPOpts->Get2ndAtom();
		text = mmp::Format("\tBond %ld-%ld", a1+1, a2+1);
		Buffer->PutText(text.c_str());
	}
	if (lPOpts->PlotBondAngle()) {
		a1 = lPOpts->Get1stAtom();
		a2 = lPOpts->Get2ndAtom();
		a3 = lPOpts->Get3rdAtom();
		text = mmp::Format("\tAngle %ld-%ld-%ld", a1+1, a2+1, a3+1);
		Buffer->PutText(text.c_str());
	}
	Buffer->WriteLine("", true);

	Frame * lFrame = MainData->GetFirstFrame();
	float	UnitFactor = 1.0f;
	if (lEOpts->GetDisplayUnits() == kKCalPerMole) UnitFactor = kHartreeTokCalPMol;
	long NumFrames = MainData->GetNumFrames();
	if (!AllFrames) {
		lFrame = MainData->GetCurrentFramePtr();
		NumFrames = 1;
	}
	for (long i=0; i<NumFrames; ++i) {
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

		lFrame = lFrame->GetNextFrame();
		if (!lFrame) break;
	}
}
void MolDisplayWin::WriteFrequencies(BufferFile * Buffer) {
	std::string text;
	Frame * lFrame;
	lFrame = MainData->GetCurrentFramePtr();

	if (!lFrame->GetFrequencies()) return;

	bool haveInten = (lFrame->GetFrequencies()->Intensities.size() > 0);
	bool haveRaman = (lFrame->GetFrequencies()->RamanIntensity.size() > 0);

	Buffer->PutText("Frequency\tIntensity");
	if (haveRaman) Buffer->PutText("\tRaman Intensity");
	Buffer->WriteLine("", true);
	for (long i=0; i<lFrame->GetFrequencies()->GetNumModes(); ++i) {
		Buffer->PutText(lFrame->GetFrequencies()->Frequencies[i].c_str());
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
}
void MolDisplayWin::WriteXYZFile(BufferFile * Buffer, bool AllFrames, bool AllModes,
	bool AnimateMode) {
	std::string text;

	Frame * lFrame;
	lFrame = MainData->GetFirstFrame();
	long NumFrames = MainData->GetNumFrames();
	if (!AllFrames) {
		lFrame = MainData->GetCurrentFramePtr();
		NumFrames = 1;
	}

	if (AnimateMode) {	//One geometry with all normal modes
		if (!lFrame->GetFrequencies()) return;
		mpAtom * lAtoms = lFrame->GetAtomData();
		long	i, iatm;
		long cmode = (lFrame->GetNumAtoms())*(lFrame->GetFrequencies()->CurrentMode);
		std::vector<CPoint3D> ModeOffset(lFrame->GetNumAtoms());
		std::vector<CPoint3D> tempAtoms(lFrame->GetNumAtoms());
		float	VectorScale = Prefs->GetVectorScale();
		float offsetFactor = 1.0/40.0;
		for (iatm=0; iatm<(lFrame->GetNumAtoms()); ++iatm) {
			tempAtoms[iatm] = lAtoms[iatm].Position;
			ModeOffset[iatm] = lFrame->GetFrequencies()->NormMode[iatm+cmode];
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
					lFrame->GetFrequencies()->Frequencies[lFrame->GetFrequencies()->CurrentMode].c_str(), i+1);
			Buffer->WriteLine(text, true);
			for (long j=0; j<lFrame->GetNumAtoms(); ++j) {
				const std::string Label = Prefs->GetAtomLabel(lAtoms[j].Type-1);
				text = mmp::Format("%s %.4f %.4f %.4f", Label.c_str(), tempAtoms[j].x,
					tempAtoms[j].y, tempAtoms[j].z);
				Buffer->PutText(text.c_str());
				CPoint3D * lMode = &(lFrame->GetFrequencies()->NormMode[(j + cmode)]);
				text = mmp::Format(" %.4f %.4f %.4f", lMode->x, lMode->y, lMode->z);
				Buffer->WriteLine(text, true);
			}
		}
	} else if (AllModes) {
		if (!lFrame->GetFrequencies()) return;
			mpAtom * lAtoms = lFrame->GetAtomData();
		for (long i=0; i<lFrame->GetFrequencies()->GetNumModes(); ++i) {
			text = mmp::Format("%ld", lFrame->GetNumAtoms());
			Buffer->WriteLine(text, true);
			text = mmp::Format("Frequency %s", 
					lFrame->GetFrequencies()->Frequencies[i].c_str());
			Buffer->WriteLine(text, true);
			for (long j=0; j<lFrame->GetNumAtoms(); ++j) {
				const std::string Label = Prefs->GetAtomLabel(lAtoms[j].Type-1);
				text = mmp::Format("%s %.4f %.4f %.4f", Label.c_str(), lAtoms[j].Position.x,
					lAtoms[j].Position.y, lAtoms[j].Position.z);
				Buffer->PutText(text.c_str());
				long cmode = (lFrame->GetNumAtoms())*i;
				CPoint3D * lMode = &(lFrame->GetFrequencies()->NormMode[(j + cmode)]);
				text = mmp::Format(" %.4f %.4f %.4f", lMode->x, lMode->y, lMode->z);
				Buffer->WriteLine(text, true);
			}
		}
	} else {	
		for (long i=0; i<NumFrames; ++i) {
				mpAtom * lAtoms = lFrame->GetAtomData();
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
						long cmode = (lFrame->GetNumAtoms())*(lFrame->GetFrequencies()->CurrentMode);
						CPoint3D * lMode = &(lFrame->GetFrequencies()->NormMode[(j + cmode)]);
						text = mmp::Format(" %.4f %.4f %.4f", lMode->x, lMode->y, lMode->z);
						Buffer->PutText(text.c_str());
					}
				}
				Buffer->WriteLine("", true);
			}
			lFrame = lFrame->GetNextFrame();
			if (!lFrame) break;
		}
	}
}
void MolDisplayWin::WriteMDLMolFile(BufferFile * Buffer) {
	std::string Line;
	Frame * lFrame = MainData->GetCurrentFramePtr();
		//The first line is the molecule name so copy out the current description
	if (MainData->GetDescription())
		Buffer->PutText(MainData->GetDescription());
	else if (MainData->HasInputData()) {
		const char * temp = MainData->GetInputData()->Data->GetTitle();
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
		mpAtom * lAtoms = lFrame->GetAtomData();
		long i;
	for (i=0; i<lFrame->GetNumAtoms(); ++i) {
		const std::string Label = Prefs->GetAtomLabel(lAtoms[i].GetType()-1);
		Line = mmp::Format("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0",
			lAtoms[i].Position.x, lAtoms[i].Position.y,
			lAtoms[i].Position.z, Label.c_str());
		Buffer->WriteLine(Line, true);
	}
	if (lFrame->GetNumBonds() > 0) {
		Bond * lBonds = lFrame->GetBondData();
		for (i=0; i<lFrame->GetNumBonds(); ++i) {
			int	type = lBonds[i].Order;
			if (type>3 || type<=0) type = 1;
			Line = mmp::Format("%3ld%3ld%3d  0  0  0  0", lBonds[i].Atom1+1,
				lBonds[i].Atom2+1, type);
			Buffer->WriteLine(Line, true);
		}
	}
		//Final line needs to be end line to terminate properties block
	Buffer->WriteLine("M  END", true);
}

void MolDisplayWin::WriteVRMLFile(BufferFile * Buffer) {
	Buffer->PutText("#VRML V2.0 utf8\n");  //VRML header
	Buffer->PutText("\n");

	Frame * lFrame = MainData->GetCurrentFramePtr();
	mpAtom * lAtoms = lFrame->GetAtomData();

	//drawing atoms

	long NumAtoms = lFrame->GetNumAtoms();
	float AtomScale = Prefs->GetAtomScale();
	int curAtomType;
	RGBColor * AtomColor;
	wxString tmpStr;
	float red, green, blue;

	for (long iatom=0; iatom<NumAtoms; ++iatom) {
		if (lAtoms[iatom].GetInvisibility()) continue;
		
		curAtomType = lAtoms[iatom].GetType() - 1;
		AtomColor = Prefs->GetAtomColorLoc(curAtomType);
		red = AtomColor->red/65536.0;
		green = AtomColor->green/65536.0;
		blue = AtomColor->blue/65536.0;
		
		float radius = AtomScale*Prefs->GetAtomSize(curAtomType);
		Buffer->PutText("Transform {\n");
		tmpStr.Printf(wxT("\ttranslation %f %f %f\n"), lAtoms[iatom].Position.x, 
					  lAtoms[iatom].Position.y, lAtoms[iatom].Position.z);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\tchildren [\n");
		Buffer->PutText("\t\tShape {\n");
		tmpStr.Printf(wxT("\t\t\tgeometry Sphere { radius %f }\n"), radius);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\t\t\tappearance Appearance {\n");
		tmpStr.Printf(wxT("\t\t\t\tmaterial Material { diffuseColor %f %f %f }\n"),
					  red, green, blue);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\t\t\t}\n");
		Buffer->PutText("\t\t}\n");
		Buffer->PutText("\t]\n");
		Buffer->PutText("}\n");
	}

	//drawing bonds
	Bond * lBonds = lFrame->GetBondData();
	long NumBonds = lFrame->GetNumBonds();
	double BondSize = Prefs->GetQD3DBondWidth();
	//float dotProd;
	Matrix4D rotMat;
	CPoint3D NormalOffset, NormStart = CPoint3D(0.0f, 1.0f, 0.0f);
	double theta;
	double axisX, axisY, axisZ;
	
	for (long ibond=0; ibond<NumBonds; ++ibond) {
		CPoint3D v1, v2, offset;
		long atom1 = lBonds[ibond].Atom1;
		long atom2 = lBonds[ibond].Atom2;
		//BondOrder tmpOrder = lBonds[ibond].Order;
		
		//for (int ipipe = 0; ipipe < std::max(tmpOrder,1); ++ipipe) {
		
		v1.x = lAtoms[atom1].Position.x; // + offset_vec.x * baseBondOffset +
		//3.5 * tmpBondSize * offset_vec.x * ipipe;
		v1.y = lAtoms[atom1].Position.y; //+ offset_vec.y * baseBondOffset +
		//3.5 * tmpBondSize * offset_vec.y * ipipe;
		v1.z = lAtoms[atom1].Position.z; //+ offset_vec.z * baseBondOffset +
		//3.5 * tmpBondSize * offset_vec.z * ipipe;
		v2.x = lAtoms[atom2].Position.x; //+ offset_vec.x * baseBondOffset +
		//3.5 * tmpBondSize * offset_vec.x * ipipe;
		v2.y = lAtoms[atom2].Position.y; //+ offset_vec.y * baseBondOffset +
		//3.5 * tmpBondSize * offset_vec.y * ipipe;
		v2.z = lAtoms[atom2].Position.z; //+ offset_vec.z * baseBondOffset +
		//3.5 * tmpBondSize * offset_vec.z * ipipe;
		
		offset.x = v2.x - v1.x;
		offset.y = v2.y - v1.y;
		offset.z = v2.z - v1.z;
		
		double length = offset.Magnitude();
		double radius1 = AtomScale*Prefs->GetAtomSize(lAtoms[atom1].GetType() - 1);
		double radius2 = AtomScale*Prefs->GetAtomSize(lAtoms[atom2].GetType() - 1);
		double percent1 = radius1/length;
		double percent2 = radius2/length;
		double centerPercent = 0.5 + 0.5*(percent1-percent2);
		
		if (length>0.00001) {
			NormalOffset.x = offset.x/length;
			NormalOffset.y = offset.y/length;
			NormalOffset.z = offset.z/length;
		} else {
			NormalOffset.x=NormalOffset.y=NormalOffset.z=0.0f;
		}

		SetRotationMatrix(rotMat, &NormStart, &NormalOffset);

		double tmp1 = rotMat[2][1]-rotMat[1][2];
		double tmp2 = rotMat[0][2]-rotMat[2][0];
		double tmp3 = rotMat[1][0]-rotMat[0][1];
		double dev = sqrt(tmp1*tmp1+tmp2*tmp2+tmp3*tmp3);
		theta = -1 * acos((rotMat[0][0] + rotMat[1][1] + rotMat[2][2] - 1)/2);

		if (fabs(dev) > 0.0000001 ) {
			axisX = (rotMat[2][1] - rotMat[1][2]) / dev;
			axisY = (rotMat[0][2] - rotMat[2][0]) / dev;
			axisZ = (rotMat[1][0] - rotMat[0][1]) / dev;
		}

		CPoint3D v3; //first half bond from atom 1
		v3.x = centerPercent*(v2.x - v1.x)+v1.x;
		v3.y = centerPercent*(v2.y - v1.y)+v1.y;
		v3.z = centerPercent*(v2.z - v1.z)+v1.z;
		
		curAtomType = lAtoms[atom1].GetType() - 1;
		AtomColor = Prefs->GetAtomColorLoc(curAtomType);
		red = AtomColor->red/65536.0;
		green = AtomColor->green/65536.0;
		blue = AtomColor->blue/65536.0;
		
		Buffer->PutText("Transform {\n");
		
		if (fabs(dev) > 0.000001) {
			tmpStr.Printf(wxT("\trotation %lf %lf %lf %lf\n"), axisX, axisY, axisZ, theta);
			Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		}
		tmpStr.Printf(wxT("\ttranslation %lf %lf %lf\n"), (v1.x+v3.x)/2, (v1.y+v3.y)/2, (v1.z+v3.z)/2);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\tchildren [\n");
		Buffer->PutText("\t\tShape {\n");
		tmpStr.Printf(wxT("\t\t\tgeometry Cylinder { radius %lf height %lf}\n"), BondSize, (centerPercent)*length);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\t\t\tappearance Appearance {\n");
		tmpStr.Printf(wxT("\t\t\t\tmaterial Material { diffuseColor %f %f %f }\n"),
					  red, green, blue);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\t\t\t}\n");
		Buffer->PutText("\t\t}\n");
		Buffer->PutText("\t]\n");
		Buffer->PutText("}\n");
		
		curAtomType = lAtoms[atom2].GetType() - 1;
		AtomColor = Prefs->GetAtomColorLoc(curAtomType);
		red = AtomColor->red/65536.0;
		green = AtomColor->green/65536.0;
		blue = AtomColor->blue/65536.0;
		
		Buffer->PutText("Transform {\n");
		
		if (fabs(dev) > 0.000001) {
			tmpStr.Printf(wxT("\trotation %lf %lf %lf %lf\n"), axisX, axisY, axisZ, theta);
			Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		}
		tmpStr.Printf(wxT("\ttranslation %lf %lf %lf\n"), (v2.x+v3.x)/2, (v2.y+v3.y)/2, (v2.z+v3.z)/2);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\tchildren [\n");
		Buffer->PutText("\t\tShape {\n");
		tmpStr.Printf(wxT("\t\t\tgeometry Cylinder { radius %lf height %lf}\n"), BondSize, (1-centerPercent)*length);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\t\t\tappearance Appearance {\n");
		tmpStr.Printf(wxT("\t\t\t\tmaterial Material { diffuseColor %f %f %f }\n"),
					  red, green, blue);
		Buffer->PutText(tmpStr.mb_str(wxConvUTF8));
		Buffer->PutText("\t\t\t}\n");
		Buffer->PutText("\t\t}\n");
		Buffer->PutText("\t]\n");
		Buffer->PutText("}\n");
	}
}

void MolDisplayWin::WritePOVFile(BufferFile *Buffer) {

	MainData->ExportPOV(Buffer, Prefs);

}

void General2DSurface::ReadGrid(const bool Square, const bool UseMult, const double & MultValue) {
    wxString filename = wxFileSelector(wxT("Choose a file containing the surface data."));
    //We are looking for $ VEC groups. Scan to see how many are there. If more than 1 the user will
    //have to choose.
	FILE * myfile = NULL;
    if (!filename.empty()) {
        myfile = fopen(filename.mb_str(wxConvUTF8), "rb");
        if (myfile == NULL) {
            MessageAlert("Unable to open the selected file!");
			return;
        }
	} else
		return;
	bool FirstFile = Grid.empty();
	
//Ok got a file, create a buffer for it and then attempt to read it in
	if (FirstFile) {
		Label.clear();
		FreeGrid();
	}

	BufferFile * Buffer = NULL;

	bool	success = false;
	long	LineLength, LinePos;
	short	scanerr;
	CPoint3D	tempPt;
	try {
			char Line[kMaxLineLength];
		Buffer = new BufferFile(myfile, false);
		Buffer->GetLine(Line);
		if (FirstFile) SetLabel(Line);
		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "%ld", &LinePos);
		if ((scanerr != 1)||(LinePos<=0)) {
			LogMessage("The second line must contain the # of grid points.");
			throw DataError();
		}
		if (FirstFile) NumGridPoints = LinePos;
		else if (LinePos != NumGridPoints) {
			LogMessage("The number of grid points does not match the existing grid!");
			throw DataError();
		}
		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "%f%f%f", &(tempPt.x), &(tempPt.y), &(tempPt.z));
		if (scanerr != 3) {
			LogMessage("Could not parse the x, y, and z values for the origin of the 3D grid.");
			throw DataError();
		}
		if (FirstFile) Origin = tempPt;
		else if ((fabs(tempPt.x) < fabs(100*(tempPt.x-Origin.x)))||
				(fabs(tempPt.y) < fabs(100*(tempPt.y-Origin.y)))||
				 (fabs(tempPt.z) < fabs(100*(tempPt.z-Origin.z)))) {
					LogMessage("The origin of the file grid does not match the current origin!");
					throw DataError();
		}
		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "%f%f%f", &(tempPt.x), &(tempPt.y), &(tempPt.z));
		if (scanerr != 3) {
			LogMessage("The fourth line must contain a 3D vector indicating the increment along the first side of the grid.");
			throw DataError();
		}
		if (FirstFile) XInc = tempPt;
		else if ((fabs(tempPt.x) < fabs(100*(tempPt.x-XInc.x)))||
				(fabs(tempPt.y) < fabs(100*(tempPt.y-XInc.y)))||
				 (fabs(tempPt.z) < fabs(100*(tempPt.z-XInc.z)))) {
					LogMessage("The first increment vector does not match the current grid!");
					throw DataError();
		}
		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "%f%f%f", &(tempPt.x), &(tempPt.y), &(tempPt.z));
		if (scanerr != 3) {
			LogMessage("The fifth line must contain a 3D vector indicating the increment along the second grid direction.");
			throw DataError();
		}
		if (FirstFile) YInc = tempPt;
		else if ((fabs(tempPt.x) < fabs(100*(tempPt.x-YInc.x)))||
				(fabs(tempPt.y) < fabs(100*(tempPt.y-YInc.y)))||
				 (fabs(tempPt.z) < fabs(100*(tempPt.z-YInc.z)))) {
					LogMessage("The second increment vector does not match the current grid!");
					throw DataError();
		}
			//allocate memory for the grid
		long TotalPoints = NumGridPoints*NumGridPoints;
		if (FirstFile) {
			AllocateGrid(TotalPoints);
		}
		if (Grid.empty()) throw MemoryError();	//no points to read
		float * lGrid = Grid.data();
		if (FirstFile) for (LinePos=0; LinePos<TotalPoints; ++LinePos)
			lGrid[LinePos] = 0.0;
		Buffer->GetLine(Line);
		LinePos = 0;
		LineLength = strlen(Line);
		long n=0;
		float tempF;
		GridMax = -1.0e20;	//init the Grid max to a value sure to be changed later
		GridMin = 1.0e20;
		while (n<TotalPoints) {
			if (LinePos>=LineLength) {
				Buffer->GetLine(Line);
				LinePos = 0;
				LineLength = strlen(Line);
			}
				int nchar;
			scanerr = sscanf(&(Line[LinePos]), "%f%n", &tempF, &nchar);
			if (scanerr != 1) {
				Buffer->GetLine(Line);
				LinePos = 0;
				LineLength = strlen(Line);
				scanerr = sscanf(&(Line[LinePos]), "%f%n", &tempF, &nchar);
			}
			if (Square) tempF *= tempF;
			if (UseMult) tempF *= MultValue;
			lGrid[n] += tempF;
			GridMax = std::max(GridMax, lGrid[n]);
			GridMin = std::min(GridMin, lGrid[n]);
			LinePos += nchar;
			++n;
		}

		success = true;
	}
	catch (DataError /*Error*/) {}
	catch (FileError Error) { Error.WriteError();}
	catch (...) {
		success = false;
	}
	if (!success && FirstFile) {	//invalid data or out of memory, etc
		Label.clear();
		FreeGrid();
	}
	if (Buffer) delete Buffer;
	fclose(myfile);
}
void General3DSurface::ReadGrid(const bool Square, const bool UseValue, const double & MultValue) {
	//First prompt the user for the file
    wxString filename = wxFileSelector(wxT("Choose a file containing the surface data."));
	FILE * myfile = NULL;
    if (!filename.empty()) {
        myfile = fopen(filename.mb_str(wxConvUTF8), "rb");
        if (myfile == NULL) {
            MessageAlert("Unable to open the selected file!");
			return;
        }
	} else
		return;

	bool FirstFile = Grid.empty();

//Ok got a file, create a buffer for it and then attempt to read it in
	if (FirstFile) {	//shouldn't have old data if the first file...
		Label.clear();
		FreeGrid();
		FreeContour();
	}

	BufferFile * Buffer = NULL;

	bool	success = false;
	long	LineLength, LinePos, tempL;
	CPoint3D	tempPt;
	short	scanerr;
	try {
			char Line[kMaxLineLength];
		Buffer = new BufferFile(myfile, false);
		Buffer->GetLine(Line);
		if (FirstFile) SetLabel(Line);	//grab the label only if this is the first data file

		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "%ld%ld%ld", &LineLength, &LinePos, &tempL);
		if ((scanerr != 3)||(LineLength<=0)||(LinePos<=0)||(tempL<=0)) {
			LogMessage("The second line must contain the # of x, y, and z grid points.");
			throw DataError();
		}
		if (FirstFile) {
			NumXGridPoints = LineLength;
			NumYGridPoints = LinePos;
			NumZGridPoints = tempL;
		} else if ((NumXGridPoints!=LineLength)||(NumYGridPoints!=LinePos)||
				   (NumZGridPoints!=tempL)) {
			LogMessage("The number of grid points does not match the existing grid!");
			throw DataError();
		}

		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "%f%f%f", &(tempPt.x), &(tempPt.y), &(tempPt.z));
		if (scanerr != 3) {
			LogMessage("Could not parse the x, y, and z values for the origin of the 3D grid.");
			throw DataError();
		}
		if (FirstFile) Origin = tempPt;
		else if ((fabs(tempPt.x) < fabs(100*(tempPt.x-Origin.x)))||
				(fabs(tempPt.y) < fabs(100*(tempPt.y-Origin.y)))||
				 (fabs(tempPt.z) < fabs(100*(tempPt.z-Origin.z)))) {
					LogMessage("The origin of the file grid does not match the current origin!");
					throw DataError();
		}

		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "%f%f%f", &(tempPt.x), &(tempPt.y), &(tempPt.z));
		if (scanerr != 3) {
			LogMessage("Could not parse the x, y, and z increment values from the fourth line.");
			throw DataError();
		}
		if (FirstFile) {
			XGridInc = tempPt.x;
			YGridInc = tempPt.y;
			ZGridInc = tempPt.z;
		} else if ((fabs(tempPt.x) < fabs(100*(tempPt.x-XGridInc)))||
				(fabs(tempPt.y) < fabs(100*(tempPt.y-YGridInc)))||
				   (fabs(tempPt.z) < fabs(100*(tempPt.z-ZGridInc)))) {
					LogMessage("The x, y, and z grid increments must match those of the existing grid.");
					throw DataError();
		}
			//allocate memory for the grid (if needed)
		long TotalPoints = NumXGridPoints*NumYGridPoints*NumZGridPoints;
		if (FirstFile) AllocateGrid(TotalPoints);
		if (Grid.empty()) throw MemoryError();	//no points to read
			float * lGrid = Grid.data();
		if (FirstFile) for (LinePos=0; LinePos<TotalPoints; ++LinePos)
			lGrid[LinePos] = 0.0;
		Buffer->GetLine(Line);
		LinePos = 0;
		LineLength = strlen(Line);
		long n=0;
		float tempF;
		GridMax = -1.0e20;	//init the Grid max to a value sure to be changed later
		GridMin = 1.0e20;
		while (n<TotalPoints) {
			if (LinePos>=LineLength) {
				Buffer->GetLine(Line);
				LinePos = 0;
				LineLength = strlen(Line);
			}
				int nchar;
			scanerr = sscanf(&(Line[LinePos]), "%f%n", &tempF, &nchar);
			if (scanerr != 1) {
				Buffer->GetLine(Line);
				LinePos = 0;
				LineLength = strlen(Line);
				scanerr = sscanf(&(Line[LinePos]), "%f%n", &tempF, &nchar);
			}
			if (Square) tempF *= tempF;
			if (UseValue) tempF *= MultValue;
			lGrid[n] += tempF;
			GridMax = std::max(GridMax, lGrid[n]);
			GridMin = std::min(GridMin, lGrid[n]);
			LinePos += nchar;
			++n;
		}

		success = true;
	}
	catch (DataError /*Error*/) {}
	catch (FileError Error) { Error.WriteError();}
	catch (...) {
		success = false;
	}
	if (!success && FirstFile) {	//invalid data or out of memory, etc
		Label.clear();
		FreeGrid();
	}
	if (Buffer) delete Buffer;
	fclose(myfile);
}
