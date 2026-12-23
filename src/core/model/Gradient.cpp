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
#include "Math3D.h"
#include <algorithm>
#include <cmath>

GradientData::GradientData(void) {
	RMS = -1.0f;	//placeholder only, see HasRMS
	Maximum = 0.0f;	//placeholder only, see HasMaximum
	RMSKnown = false;
	MaximumKnown = false;
}
//Buffer should be positioned at the nserch line
bool GradientData::ParseGAMESSGradient(BufferFile * Buffer, long NumAtoms,
		FileOffset SearchLength, int Style) {
	bool result = false;
	char	Line[kMaxLineLength], token[kMaxLineLength];
	float	nucCharge;
	long	scanerr = 0, iline, test;

	FileOffset	StartPosition = Buffer->GetFilePos();
	//read in the complete cartesian gradient
	CartesianGradient.assign(static_cast<size_t>(NumAtoms), CPoint3D());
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
				CartesianGradient.clear();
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
				CartesianGradient.clear();
				result = false;
				Buffer->SetFilePos(StartPosition);
				break;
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
void GradientData::SetVectors(std::vector<CPoint3D> vectors) {
	CartesianGradient = std::move(vectors);
	RMSKnown = MaximumKnown = false;
	DeriveSummaryFromVectors();
}
void GradientData::Rotate(const Matrix4D transform) {
	for (CPoint3D & vector : CartesianGradient) {
		CPoint3D turned;
		Rotate3DOffset(transform, vector, &turned);
		vector = turned;
	}
}
void GradientData::DeriveSummaryFromVectors(void) {
	if (CartesianGradient.empty()) return;
	const long CartAllocation = static_cast<long>(CartesianGradient.size());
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
	if ((theAtom>=0)&&(theAtom<static_cast<long>(CartesianGradient.size()))) {
		GradientVector = CartesianGradient[theAtom];
		return true;
	}
	return false;
}
