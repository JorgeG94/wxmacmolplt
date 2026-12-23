/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* VRML and POV-Ray export, moved out of the application's MolDisplayWin. */

#include "ExportWriters.h"
#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Math3D.h"
#include "BFiles.h"
#include "Prefs.h"
#include "StringFormat.h"
#include <cmath>
#include <string>

namespace mmp {

void WriteVRML(BufferFile & out, const MoleculeData & data, const WinPrefs & prefs) {
	BufferFile * Buffer = &out;
	const MoleculeData * MainData = &data;
	const WinPrefs * Prefs = &prefs;
	Buffer->PutText("#VRML V2.0 utf8\n");  //VRML header
	Buffer->PutText("\n");

	const Frame * lFrame = MainData->GetCurrentFramePtr();
	const mpAtom * lAtoms = lFrame->GetAtomData();

	//drawing atoms

	long NumAtoms = lFrame->GetNumAtoms();
	float AtomScale = Prefs->GetAtomScale();
	int curAtomType;
	const RGBColor * AtomColor;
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
		Buffer->PutText(mmp::Format("\ttranslation %f %f %f\n", lAtoms[iatom].Position.x, 
					  lAtoms[iatom].Position.y, lAtoms[iatom].Position.z).c_str());
		Buffer->PutText("\tchildren [\n");
		Buffer->PutText("\t\tShape {\n");
		Buffer->PutText(mmp::Format("\t\t\tgeometry Sphere { radius %f }\n", radius).c_str());
		Buffer->PutText("\t\t\tappearance Appearance {\n");
		Buffer->PutText(mmp::Format("\t\t\t\tmaterial Material { diffuseColor %f %f %f }\n",
					  red, green, blue).c_str());
		Buffer->PutText("\t\t\t}\n");
		Buffer->PutText("\t\t}\n");
		Buffer->PutText("\t]\n");
		Buffer->PutText("}\n");
	}

	//drawing bonds
	const Bond * lBonds = lFrame->GetBondData();
	long NumBonds = lFrame->GetNumBonds();
	double BondSize = Prefs->GetQD3DBondWidth();
	//float dotProd;
	Matrix4D rotMat;
	CPoint3D NormalOffset, NormStart = CPoint3D(0.0f, 1.0f, 0.0f);
	double theta;
	double axisX = 0.0, axisY = 0.0, axisZ = 0.0;
	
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
			Buffer->PutText(mmp::Format("\trotation %lf %lf %lf %lf\n", axisX, axisY, axisZ, theta).c_str());
		}
		Buffer->PutText(mmp::Format("\ttranslation %lf %lf %lf\n", (v1.x+v3.x)/2, (v1.y+v3.y)/2, (v1.z+v3.z)/2).c_str());
		Buffer->PutText("\tchildren [\n");
		Buffer->PutText("\t\tShape {\n");
		Buffer->PutText(mmp::Format("\t\t\tgeometry Cylinder { radius %lf height %lf}\n", BondSize, (centerPercent)*length).c_str());
		Buffer->PutText("\t\t\tappearance Appearance {\n");
		Buffer->PutText(mmp::Format("\t\t\t\tmaterial Material { diffuseColor %f %f %f }\n",
					  red, green, blue).c_str());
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
			Buffer->PutText(mmp::Format("\trotation %lf %lf %lf %lf\n", axisX, axisY, axisZ, theta).c_str());
		}
		Buffer->PutText(mmp::Format("\ttranslation %lf %lf %lf\n", (v2.x+v3.x)/2, (v2.y+v3.y)/2, (v2.z+v3.z)/2).c_str());
		Buffer->PutText("\tchildren [\n");
		Buffer->PutText("\t\tShape {\n");
		Buffer->PutText(mmp::Format("\t\t\tgeometry Cylinder { radius %lf height %lf}\n", BondSize, (1-centerPercent)*length).c_str());
		Buffer->PutText("\t\t\tappearance Appearance {\n");
		Buffer->PutText(mmp::Format("\t\t\t\tmaterial Material { diffuseColor %f %f %f }\n",
					  red, green, blue).c_str());
		Buffer->PutText("\t\t\t}\n");
		Buffer->PutText("\t\t}\n");
		Buffer->PutText("\t]\n");
		Buffer->PutText("}\n");
	}
	out.Flush();
}

void WritePOVRay(BufferFile & out, MoleculeData & data, WinPrefs & prefs) {
	data.ExportPOV(&out, &prefs);
	out.Flush();
}

}	// namespace mmp
