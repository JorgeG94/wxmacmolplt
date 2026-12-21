/*
 *  (c) 2004-2011 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Global Definitions:	Written by Brett Bode - January 1998

	Machine specific data type and compiler directives should be
	placed in this file to be included in every other source file.

	Created by Brett Bode  July 1994
	many additions and changes up to version 1.2 in January 1995
	Major revamping of the master data structure for multiple frames January 1995
	Most stuff moved elsewhere for the major rewrite done in September 1996
	Macintosh (PPC and 68K) directives generalized for Rhapsody 1/1998 BMB
	
*/

#ifndef _GlobalDefs_
#define _GlobalDefs_

//This needs to get put into the build system...
#define wxMacMolPlt_VERSION "7.7.3"

//activate the following line to use the interactive editor
// please add CXXFLAGS=-DENABLE_INTERACTIVE_MODE to your configure step rather
// than changing this file!
#ifndef ENABLE_INTERACTIVE_MODE
#define ENABLE_INTERACTIVE_MODE
#endif
//Activate to allow quicktime movie export on Mac
//#define __MAC_USE_QUICKTIME__

//When building on a Mac the following types will get picked up from system headers
//prior to 2.9 WXOSX_CARBON wasn't defined, but is implied. It seems easier to define it than
//complicate the checks elsewhere.
struct RGBColor {
	unsigned short 					red;						/*magnitude of red component*/
	unsigned short 					green;						/*magnitude of green component*/
	unsigned short 					blue;						/*magnitude of blue component*/
};

#ifdef _MSC_VER
//VS apparently lacks these functions
int strcasecmp(const char * a, const char * b);
int strncasecmp(const char * a, const char * b, int l);
#endif

typedef char * Ptr;
typedef unsigned char Boolean;
typedef unsigned char Str255 [256];

// Last users: src/core/io/BFiles.cpp. Everything else uses std::min/std::max;
// remove these two macros when BFiles.cpp does.
#define MAX(x, y)		(((x)>(y)) ? (x) : (y))
#define MIN(x, y)		(((x)>(y)) ? (y) : (x))

//#define ChipmanCode	1	//Define to include the Chipman solvent surface code

/// A window rectangle in screen coordinates; -1 means "not set".
struct WindowRect {
	int x = -1, y = -1, width = -1, height = -1;
};

/// A point in window pixel coordinates (mouse positions for the trackball).
struct ScreenPoint {
	int x, y;
	ScreenPoint(int px = 0, int py = 0) : x(px), y(py) {}
};

/// A position or size in a file (64-bit, for large files).
typedef long long FileOffset;

#include "Messages.h"	// LogMessage, LogWarning, MessageAlert

//Useful constants
inline constexpr double kBohr2AngConversion = 0.52917724924;	/*Bohrs to Angstroms*/
inline constexpr double kAng2BohrConversion = 1.889725988;	/*Angstroms to Bohrs*/
inline constexpr double kDebyeToAU = 0.39342724704;	/*Debyes to AUs for charge dipoles*/
inline constexpr double kRadToDegree = 57.29577951;	//Radians to Degrees conversion factor
inline constexpr double kPi = 3.141592654;
inline constexpr double kHartreeTokCalPMol = 627.5098;	//Convert Hartree to kCal/mole
inline constexpr double kCosErrorTolerance = 1.0001;	//Dihedral tolerance for converting
inline constexpr double kZeroTolerance = 1.0e-7;	//to/from internal coords

typedef enum {
	MMP_NULL,
	MMP_ATOM,
	MMP_BOND,
	MMP_ANNOTATION,
	MMP_1DSURFACE
} MMP_object_t;

#endif
