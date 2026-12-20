/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	Gradient.cpp

	Class to organize data about the gradient at a particular geometry

	BMB - 6/1998
	Fixed parse bug where the RMS value was missed if the cartesian gradiant is missing - BMB 4/2002
*/
#include "Globals.h"
#include "MyTypes.h"
#include "Gradient.h"
#include "BFiles.h"
#include <algorithm>
#include <cmath>

GradientData::GradientData(void) {
	RMS = -1.0f;	//placeholder only, see HasRMS
	Maximum = 0.0f;	//placeholder only, see HasMaximum
	RMSKnown = false;
	MaximumKnown = false;
	CartesianGradient = NULL;
	CartAllocation = 0;
}

GradientData::~GradientData(void) {
	if (CartesianGradient) delete [] CartesianGradient;
}
//Buffer should be positioned at the nserch line
bool GradientData::ParseGAMESSGradient(BufferFile * Buffer, long NumAtoms,
		FileOffset SearchLength, int Style) {
	bool result = false;
	char	Line[kMaxLineLength], token[kMaxLineLength];
	float	nucCharge;
	long	scanerr, iline, test;

	FileOffset	StartPosition = Buffer->GetFilePos();
	//read in the complete cartesian gradient
	CartesianGradient = new CPoint3D[NumAtoms];
	CartAllocation = NumAtoms;
	if (CartesianGradient) {
		result = true;
		if (Style) {	//new style gradient output sans actual coordinates
			Buffer->SkipnLines(7);
			int lscantarget = 6;
			if (Style == 2) lscantarget = 5;
			for (iline=0; iline<NumAtoms; iline++) {
				Buffer->GetLine(Line);
				if (Style == 1)
					scanerr = sscanf(Line, "%ld %s %f %f %f %f", &test, token, &nucCharge,
									 &(CartesianGradient[iline].x), &(CartesianGradient[iline].y),
									 &(CartesianGradient[iline].z));
				else if (Style == 2)
					scanerr = sscanf(Line, "%ld %s %f %f %f", &test, token,
									 &(CartesianGradient[iline].x), &(CartesianGradient[iline].y),
									 &(CartesianGradient[iline].z));
				if ((scanerr != lscantarget)||(test!=(iline+1))) {
					delete [] CartesianGradient;
					CartesianGradient = NULL;
					CartAllocation = 0;
					result = false;
					Buffer->SetFilePos(StartPosition);
					break;
				}
			}
		} else {		//old style, both coords and gradient on each line
			float	xc, yc, zc;
			Buffer->SkipnLines(9);
			for (iline=0; iline<NumAtoms; iline++) {
				Buffer->GetLine(Line);
				scanerr = sscanf(Line, "%ld %s %f %f %f %f %f %f %f", &test, token,
					&nucCharge, &xc, &yc, &zc, &(CartesianGradient[iline].x),
					&(CartesianGradient[iline].y), &(CartesianGradient[iline].z));
				if ((scanerr != 9)||(test!=(iline+1))) {
					delete [] CartesianGradient;
					CartesianGradient = NULL;
					CartAllocation = 0;
					result = false;
					Buffer->SetFilePos(StartPosition);
					break;
				}
			}
		}
	}

	//read in the maximum and rms gradient
	if (Buffer->LocateKeyWord("MAXIMUM GRADIENT", 16, SearchLength)) {
		Buffer->GetLine(Line);
		float value;
		scanerr = sscanf(Line, "MAXIMUM GRADIENT = %f", &value);
		if (scanerr == 1) {
			SetMaximum(value);
			result = true;
		}
		Buffer->BackupnLines(2);
	}
	if (result && Buffer->LocateKeyWord("RMS GRADIENT", 12, SearchLength)) {
		Buffer->GetLine(Line);
		float value;
		scanerr = sscanf(Line, "RMS GRADIENT = %f", &value);
		if (scanerr == 1) SetRMS(value);
		else result = false;
	}
	if (result) DeriveSummaryFromVectors();

	return result;
}
void GradientData::DeriveSummaryFromVectors(void) {
	if (!CartesianGradient || CartAllocation <= 0) return;
	double sumSquares = 0.0, largest = 0.0;
	for (long i = 0; i < CartAllocation; i++) {
		const float components[3] = {CartesianGradient[i].x, CartesianGradient[i].y,
			CartesianGradient[i].z};
		for (float component : components) {
			sumSquares += (double) component * component;
			largest = std::max(largest, (double) std::fabs(component));
		}
	}
	if (!RMSKnown) SetRMS((float) std::sqrt(sumSquares / (3.0 * CartAllocation)));
	if (!MaximumKnown) SetMaximum((float) largest);
}
bool GradientData::RetrieveAtomGradient(long theAtom, CPoint3D & GradientVector) const {
	if ((CartesianGradient!=NULL)&&(theAtom<CartAllocation)) {
		GradientVector = CartesianGradient[theAtom];
		return true;
	}
	return false;
}
