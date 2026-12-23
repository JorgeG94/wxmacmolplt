/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Most text file parsing routines

	1/1998 - Modified the GAMESS log file parsing code for the new format BMB
	10/1998 - GAMESS log files also read in normal mode intensities BMB
	11/1998 - Added MDL MolFile input/export code BMB
	12/1998 - modified fragment parser routines BMB
	8/2000 - Fixed log file parser for new MCSCF orbital header and new basis set format
	1/2001 - Moved normal mode parser to Frame::ParseNormalModes BMB
	1/2001 - Added exception class UserCancel to more cleanly handle Progress aborts BMB
	2/2001 - Added check to allow user to disable the change of the creator type for text files BMB
	9/2001 - Fixed initial fragment parser to account for change in GAMESS log file output BMB
	11/2001 - ROHF logs now obtain the correct beta orbital occupation BMB
	11/2001 - OpenGAMESSDRC updated for the modified header in DRC output BMB
	3/2002 - Fixed bug when keywords appear in the Run Title BMB
	3/2002 - Redid ReadControlOptions to remove any order dependance among keywords BMB
	4/2002 - Modified initial fragment parser and fragment energy search BMB
	5/2004 - Modified atomic label parsing to fix conflict between Zr/ZN and fragments BMB
	10/2007 - Added import support for Molkel (.MKL) files ?/BMB/DMR
	6/2008 - Added import support for MOPAC input (.MOP) and archive (.ARC) files DMR
*/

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
#include "Log.h"
#include <chrono>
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


	//Local function definitions
bool ReadGVBOccupancy(BufferFile * Buffer, long NumPairOrbs, long MaxOrbs, float * Occupancy);

void FileError::WriteError(void) const {
	if (Error == eofErr)
		LogMessage("Unexpected End Of File. Please check to make sure the file is complete.");
	else {
		LogMessage("File System related error. Please report error number %d.", (int) Error);
	}
}
bool FileReader::CanRead(TextFileType type) {
	switch (type) {
		case kMolType: case kGAMESSlogType: case kGAMESSIRCType: case kGAMESSDRCType:
		case kGAMESSTRJType: case kGAMESSInputType: case kXYZType: case kPDBType:
		case kMDLMolFile: case MolDenFile: case MolekelFile: case MOPACarcFile:
		case MOPACmopFile:
		case kMqcInputType:
		case kMqcOutputType:
		case kMqcOptimizationType:
		case kTercoInputType:
		case kTercoOutputType:
			return true;
		default:
			return false;
	}
}

long FileReader::Read(BufferFile * Buffer, TextFileType type, bool append, long flip, float offset) {
	switch (type) {
		case kMolType:			return append ? 0 : OpenMolPltFile(Buffer);
		case kGAMESSlogType:	return OpenGAMESSlog(Buffer, append, flip, offset);
		case kGAMESSIRCType:	return OpenGAMESSIRC(Buffer, append, flip, offset);
		case kGAMESSDRCType:	return OpenGAMESSDRC(Buffer, false, append, flip, offset);
		case kGAMESSTRJType:	return OpenGAMESSTRJ(Buffer, append, flip, offset);
		case kGAMESSInputType:	return append ? 0 : OpenGAMESSInput(Buffer);
		case kXYZType:			return OpenXYZFile(Buffer);
		case kPDBType:			return append ? 0 : OpenPDBFile(Buffer);
		case kMDLMolFile:		return append ? 0 : OpenMDLMolFile(Buffer);
		case MolDenFile:		return OpenMoldenFile(Buffer);
		case MolekelFile:		return OpenMKLFile(Buffer);
		case MOPACarcFile:
		case MOPACmopFile:		return OpenMOPACFile(Buffer, type);
		case kMqcInputType:
		case kMqcOutputType:
		case kMqcOptimizationType:
		case kTercoInputType:
		case kTercoOutputType:
			return append ? 0 : OpenProgramFile(Buffer, type);
		default:				return 0;
	}
}

long FileReader::ReadFile(const std::string & path) {
	SetSourcePath(path);
	const auto start = std::chrono::steady_clock::now();
	FILE * file = fopen(path.c_str(), "rb");
	if (!file) {
		AbortOpen("Unable to open the requested file.");
		MMP_LOG_INFO("Reading %s failed: %s", path.c_str(), abortMessage.c_str());
		return 0;
	}
	long result = 0;
	BufferFile * buffer = NULL;
	try {
		buffer = new BufferFile(file, false);
		TextFileType type = buffer->GetFileType(path.c_str());
		MMP_LOG_INFO("Reading %s (file type %d)", path.c_str(), static_cast<int>(type));
		if (type == CMLFile) {
			result = MainData->OpenCMLFile(buffer, Prefs, NULL, ProgressInd, false);
			if (!result) AbortOpen("Unable to read the CML file.");
		} else if (CanRead(type)) {
			result = Read(buffer, type);
		} else {
			AbortOpen("Unable to determine the file type.");
		}
	} catch (std::bad_alloc &) {
		AbortOpen("Not enough memory to open the file.");
	} catch (MemoryError &) {
		AbortOpen("Not enough memory to open the file.");
	} catch (UserCancel &) {
		AbortOpen("File open canceled by user");
	} catch (FileError & e) {
		e.WriteError();
		AbortOpen("Error reading the file.");
	} catch (...) {
		MMP_LOG_CAUGHT("reading the file");
		AbortOpen("Unknown error reading the file.");
	}
	if (Aborted()) result = 0;
	if (buffer) delete buffer;
	fclose(file);
	if (result > 0) {
		const Frame * frame = MainData->GetCurrentFramePtr();
		MMP_LOG_INFO(
			"Read %s: %ld frames, %ld atoms in the current one, %.0f ms", path.c_str(),
			MainData->GetNumFrames(), frame ? frame->GetNumAtoms() : 0L,
			std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start)
				.count());
	} else {
		MMP_LOG_INFO("Reading %s failed: %s", path.c_str(),
					 abortMessage.empty() ? "no data read" : abortMessage.c_str());
	}
	return result;
}

