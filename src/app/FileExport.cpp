/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Import of 2D/3D surface grids chosen with a file dialog. Split from
   Files.cpp: these are UI operations, the readers in Files.cpp are part of
   the core library. The export writers are in core/io/writers.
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
#include "Log.h"
#include "myFiles.h"
#include "MolDisplayWin.h"
#include "InputData.h"
#include "Prefs.h"
#include "StringFormat.h"
#include <string.h>
#include <string>
#include <stdio.h>
#include <algorithm>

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
	} catch (const DataError & /*Error*/) {
	} catch (const FileError & Error) {
		Error.WriteError();
	} catch (...) {
		// Out of memory, typically: the partial grid is discarded below.
		MMP_LOG_CAUGHT("reading a 2D surface grid file");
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
	} catch (const DataError & /*Error*/) {
	} catch (const FileError & Error) {
		Error.WriteError();
	} catch (...) {
		// Out of memory, typically: the partial grid is discarded below.
		MMP_LOG_CAUGHT("reading a 3D surface grid file");
		success = false;
	}
	if (!success && FirstFile) {	//invalid data or out of memory, etc
		Label.clear();
		FreeGrid();
	}
	if (Buffer) delete Buffer;
	fclose(myfile);
}
