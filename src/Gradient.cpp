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

GradientData::GradientData(void) {
	RMS = -1.0f;	//init to an impossible value for the rms
	Maximum = 0.0f;
	CartesianGradient = NULL;
	CartAllocation = 0;
}

GradientData::~GradientData(void) {
	if (CartesianGradient) delete [] CartesianGradient;
}
//Buffer should be positioned at the nserch line
bool GradientData::ParseGAMESSGradient(BufferFile * Buffer, long NumAtoms,
		wxFileOffset SearchLength, int Style) {
	bool result = false;
	char	Line[kMaxLineLength], token[kMaxLineLength];
	float	nucCharge;
	long	scanerr, iline, test;

	wxFileOffset	StartPosition = Buffer->GetFilePos();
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
		scanerr = sscanf(Line, "MAXIMUM GRADIENT = %f", &Maximum);
		if (scanerr == 1) result = true;
		Buffer->BackupnLines(2);
	}
	if (result && Buffer->LocateKeyWord("RMS GRADIENT", 12, SearchLength)) {
		Buffer->GetLine(Line);
		scanerr = sscanf(Line, "RMS GRADIENT = %f", &RMS);
		if (scanerr == 1) result = true;
		else result = false;
	}
	

	return result;
}
bool GradientData::RetrieveAtomGradient(long theAtom, CPoint3D & GradientVector) const {
	if ((CartesianGradient!=NULL)&&(theAtom<CartAllocation)) {
		GradientVector = CartesianGradient[theAtom];
		return true;
	}
	return false;
}
