/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Helpers shared by the file readers.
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
#include "myFiles.h"
#include "FileReader.h"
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
#include <algorithm>

#if defined(WIN32)
#undef AddAtom
#endif


long LocateKeyWord(const char *Buffer, const char * KeyWord, long length, long bytecount)
{	long	test=0, pos=-1;

	while (!test) {
		for (pos++; ((toupper(Buffer[pos]) != toupper(KeyWord[0]))||
					 (toupper(Buffer[pos+1]) != toupper(KeyWord[1])))&&(pos<bytecount)&&
			 (Buffer[pos]!='\0'); pos++) ;
		if (pos>=bytecount) return -1;
		if (Buffer[pos]=='\0') return -1;
		test = 2;
		while ((toupper(Buffer[pos+test]) == toupper(KeyWord[test]))&&(test<length)&&
			   ((pos+test)<bytecount)) test++;
		test = (long) test==length;
	}
	return pos;
}	/*LocateKeyWord*/
/* ParseGLogLine converts the various cartesian coordinate formats in
	GAMESS output files to my internal binary coordinate array. Type's
	less than ten mean coordinates are in Bohr and thus need conversion,
	greater than ten means they are already in Angstroms. */
long ParseGLogLine(BufferFile * Buffer, Frame * lFrame, long numExpected, long Type, float *maxsize)
{	long	LinePos=0, iscanerr=0, iatm;
	float	temp;
	char	LineText[kMaxLineLength+1];
	CPoint3D	Position;
	
	for (iatm=0; iatm<numExpected; ++iatm) {
		Buffer->GetLine(LineText);
		switch (Type) {
			case 0:	//Standard Coordinates at the top of the log file
			case 10: // IRC Log file format (same as above but in angstroms)
					//1/1998 changed standard log format to 10
				LinePos = 11;	//Skip the name and space before the nuclear charge
			break;
			case 1: //format used during geometry optimizations
				LinePos = 15;	//skip # and name before the nuclear charge
			break;
			case 2: //DRC irc and log file format, atom labels are missing
				LinePos = 1;
			break;
			default:
				LinePos = 0;
		}
		iscanerr = sscanf(&(LineText[LinePos]), "%f%f%f%f", &temp, &Position.x,
			&Position.y, &Position.z);
		if (iscanerr == 4) {	/*Convert the coordinates to Angstroms*/
			if (Type < 10) {
				Position.x *= kBohr2AngConversion;
				Position.y *= kBohr2AngConversion;
				Position.z *= kBohr2AngConversion;
			}
			*maxsize = std::max(*maxsize, Position.x);
			*maxsize = std::max(*maxsize, Position.y);
			*maxsize = std::max(*maxsize, Position.z);
			if (temp == 0) temp = 115;
			lFrame->AddAtom(temp, Position);
		} else break;
	}
	return iatm;
} /*ParseGLogLine*/
int ParseCartLine(char *Line, int *atomtype, CPoint3D *coord, CPoint3D *offset, long Mode)
{	int	iscanerr=0, junk;
	unsigned char Label[kMaxLineLength]="\0";

	if (!sscanf(Line, "%s", Label)) return -1;
	if ((Label[0] > 47)&&(Label[0] < 58)) {	/*A number? must be Gaussian style (bleah)*/
			float arg6;
		iscanerr = sscanf(Line, "%d%d%f%f%f%f",&junk, atomtype, &(coord->x),
			&(coord->y), &(coord->z), &arg6);
			//G98 adds an integer column for the 'atomic type' which is normally 0???
		if (iscanerr == 6) {
			coord->x = coord->y;
			coord->y = coord->z;
			coord->z = arg6;
		}
		if ((*atomtype>130)||(*atomtype<1))	//bad atom type: assume whole line is garbage
			return -1;
		if ((iscanerr != 5)&&(iscanerr != 6)) return -iscanerr;
	} else {
		float	tempx, tempy, tempz;

		iscanerr = sscanf(Line, "%s%f%f%f%f%f%f", Label, &(coord->x), 
			&(coord->y), &(coord->z), &tempx, &tempy, &tempz);

		if (iscanerr == 7) {
			*atomtype = SetAtomType(Label);
			if (*atomtype == 116) {
				offset->x = tempx*kDebyeToAU;	/*convert the units from Debye to AU for better viewing*/
				offset->y = tempy*kDebyeToAU;
				offset->z = tempz*kDebyeToAU;
			} else if (*atomtype == 117) {
				coord->x *= kBohr2AngConversion;
				coord->y *= kBohr2AngConversion;
				coord->z *= kBohr2AngConversion;
				offset->x = tempx*kDebyeToAU;	/*convert the units from Debye to AU for better viewing*/
				offset->y = tempy*kDebyeToAU;
				offset->z = tempz*kDebyeToAU;
				*atomtype = 116;
			} else if (Mode==-1) {	// Normal mode is not mass-weighted here!
				offset->x = tempx;
				offset->y = tempy;
				offset->z = tempz;
			}
		} else {			
			if (iscanerr == 5) {	/*looks like GAMESS unit=bohr format --  label  Atomic_num  x, y, z*/
				*atomtype = coord->x;
				coord->x = coord->y;
				coord->y = coord->z;
				coord->z = tempx;
			} else if (iscanerr == 4) {
					//Check for Fragment coords - I "think" a fragment is ZLabel#
				if (Label[0] == 'Z' || Label[0] == 'z') {
					if ((Label[2]!=0)||((Label[1]!='R')&&(Label[1]!='r')&&
						(Label[1]!='N')&&(Label[1]!='n'))) {
						Label[0] = Label[1];
						Label[1] = 0;
					}
				}
				*atomtype = SetAtomType(Label);
			} else return iscanerr;	//return the error code
		}
	}
	return iscanerr;
} /*ParseCartLine*/
bool IsDummyAtomLabel(const char * label) {
	std::string symbol(label);
	while (!symbol.empty() && isdigit(static_cast<unsigned char>(symbol.back()))) symbol.pop_back();
	for (char & c : symbol) c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
	return (symbol == "X") || (symbol == "XX") || (symbol == "BQ");
}

int SetAtomType(const unsigned char *TestLabel) {
	char	label[2];
	int result = -1;

	label[0] = TestLabel[0];	label[1]=TestLabel[1];
	if ((label[0]>96)&&(label[0]<123)) label[0] = label[0] - 32;	/* Make the first character upper case */
	if ((label[1]>64)&&(label[1]<91)) label[1] = label[1] + 32;		/* and the second character lower case */
	if ((label[1]<'a')||(label[1]>'z')) label[1] = ' ';	//Not a letter!
	switch (label[0]) {
		case 'H':
			switch (label[1]) {
				case 'e':			/* Helium */
					result = 2;
					break;
				case 'o':			/* Holmium */
					result = 67;
					break;
				case 'f':			/* Hafnium */
					result = 72;
					break;
				case 'g':			/* Mercury */
					result = 80;
					break;
				case 's':
					result = 108;
					break;
				default:			/* Hydrogen */
					result = 1;
					break;
			}
			break;
		case 'L':
			switch (label[1]) {
				case 'i':			/* Lithium */
					result = 3;
					break;
				case 'a':			/* Lathanum */
					result = 57;
					break;
				case 'u':			/* Lutetium */
					result = 71;
					break;
				case 'r':			/* Lawrencium */
					result = 103;
					break;
				case 'v':			/* Livermorium */
					result = 116;
					break;
			}
			break;
		case 'B':
			switch (label[1]) {
				case 'e':			/* Beryllium */
					result = 4;
					break;
				case 'r':			/* Bromine */
					result = 35;
					break;
				case 'a':			/* Barium */
					result = 56;
					break;
				case 'i':			/* Bismuth */
					result = 83;
					break;
				case 'k':			/* Berkelium */
					result = 97;
					break;
				case 'h':			//Bh
					result = 107;
					break;
				default:			/* Boron */
					result = 5;
					break;
			}
			break;
		case 'C':
			switch (label[1]) {
				case 'l':			/* Chlorine */
					result = 17;
					break;
				case 'a':			/* Calcium */
					result = 20;
					break;
				case 'r':			/* Chromium */
					result = 24;
					break;
				case 'o':			/* Cobalt */
					result = 27;
					break;
				case 'u':			/* Copper */
					result = 29;
					break;
				case 'd':			/* Cadmium */
					result = 48;
					break;
				case 's':			/* Cesium */
					result = 55;
					break;
				case 'e':			/* Cerium */
					result = 58;
					break;
				case 'm':			/* Curium */
					result = 96;
					break;
				case 'f':			/* Californium */
					result = 98;
					break;
				case 'n':			/* Copernicium */
					result = 112;
					break;
				default:			/* Carbon */
					result = 6;
					break;
			}
			break;
		case 'N':
			switch (label[1]) {
				case 'e':			/* Neon */
					result = 10;
					break;
				case 'a':			/* Sodium */
					result = 11;
					break;
				case 'i':			/* Nickel */
					result = 28;
					break;
				case 'b':			/* Niobium */
					result = 41;
					break;
				case 'd':			/* Neodymium */
					result = 60;
					break;
				case 'p':			/* Neptunium */
					result = 93;
					break;
				case 'o':			/* Nobelium */
					result = 102;
					break;
				default:			/* Nitrogen */
					result = 7;
					break;
			}
			break;
		case 'O':
			switch (label[1]) {
				case 's':			/* Osmium */
					result = 76;
					break;
				default:			/* Oxygen */
					result = 8;
					break;
			}
			break;
		case 'F':
			switch (label[1]) {
				case 'e':			/* Iron */
					result = 26;
					break;
				case 'r':			/* Francium */
					result = 87;
					break;
				case 'm':			/* Fermium */
					result = 100;
					break;
				case 'l':			/* Flerovium */
					result = 114;
					break;
				default:			/* Fluorine */
					result = 9;
					break;
			}
			break;
		case 'M':
			switch (label[1]) {
				case 'g':			/* Magnesium */
					result = 12;
					break;
				case 'n':			/* Manganese */
					result = 25;
					break;
				case 'o':			/* Molybdenum */
					result = 42;
					break;
				case 'd':			/* Mendelevium */
					result = 101;
					break;
				case 't':
					result = 109;
					break;
			}
			break;
		case 'A':
			switch (label[1]) {
				case 'l':			/* Aluminum */
					result = 13;
					break;
				case 'r':			/* Argon */
					result = 18;
					break;
				case 's':			/* Arsenic */
					result = 33;
					break;
				case 'g':			/* Silver */
					result = 47;
					break;
				case 'u':			/* Gold */
					result = 79;
					break;
				case 't':			/* Astatine */
					result = 85;
					break;
				case 'c':			/* Actinium */
					result = 89;
					break;
				case 'm':			/* Americium */
					result = 95;
					break;
			}
			break;
		case 'S':
			switch (label[1]) {
				case 'i':			/* Silicon */
					result = 14;
					break;
				case 'c':			/* Scandium */
					result = 21;
					break;
				case 'e':			/* Selenium */
					result = 34;
					break;
				case 'r':			/* Strontium */
					result = 38;
					break;
				case 'n':			/* Tin */
					result = 50;
					break;
				case 'b':			/* Antimony */
					result = 51;
					break;
				case 'm':			/* Samarium */
					result = 62;
					break;
				case 'g':			/* Seaborgium */
					result = 106;
					break;
				default:			/* Sulfur */
					result = 16;
					break;
			}
			break;
		case 'P':
			switch (label[1]) {
				case 'd':			/* Palladium */
					result = 46;
					break;
				case 'r':			/* Praseodymium */
					result = 59;
					break;
				case 'm':			/* Promethium */
					result = 61;
					break;
				case 't':			/* Platinum */
					result = 78;
					break;
				case 'b':			/* Lead */
					result = 82;
					break;
				case 'o':			/* Polonium */
					result = 84;
					break;
				case 'a':			/* Protoactinium */
					result = 91;
					break;
				case 'u':			/* Plutonium */
					result = 94;
					break;
				default:			/* Phosphorus */
					result = 15;
					break;
			}
			break;
		case 'K':
			switch (label[1]) {
				case 'r':			/* Krypton */
					result = 36;
					break;
				default:			/* Potassium */
					result = 19;
					break;
			}
			break;
		case 'T':
			switch (label[1]) {
				case 'i':			/* Titanium */
					result = 22;
					break;
				case 'c':			/* Technetium */
					result = 43;
					break;
				case 'e':			/* Tellurium */
					result = 52;
					break;
				case 'b':			/* Terbium */
					result = 65;
					break;
				case 'm':			/* Thullium */
					result = 69;
					break;
				case 'a':			/* Tantalum */
					result = 73;
					break;
				case 'l':			/* Thallium */
					result = 81;
					break;
				case 'h':			/* Thorium */
					result = 90;
					break;
			}
			break;
		case 'V':					/* Vanadium */
					result = 23;
					break;
		case 'Z':
			switch (label[1]) {
				case 'n':			/* Zinc */
					result = 30;
					break;
				case 'r':			/* Zirconium */
					result = 40;
					break;
			}
			break;
		case 'G':
			switch (label[1]) {
				case 'a':			/* Gallium */
					result = 31;
					break;
				case 'e':			/* Germanium */
					result = 32;
					break;
				case 'd':			/* Gadolinium */
					result = 64;
					break;
			}
			break;
		case 'R':
			switch (label[1]) {
				case 'b':			/* Rubidium */
					result = 37;
					break;
				case 'u':			/* Ruthenium */
					result = 44;
					break;
				case 'g':
					result = 111;	//Roentgenium
					break;
				case 'h':			/* Rhodium */
					result = 45;
					break;
				case 'e':			/* Rhenium */
					result = 75;
					break;
				case 'n':			/* Radon */
					result = 86;
					break;
				case 'a':			/* Radium */
					result = 88;
					break;
				case 'f':			/* Rutherfordium */
					result = 104;
					break;
			}
			break;
		case 'Y':
			switch (label[1]) {
				case 'b':			/* Ytterbium */
					result = 70;
					break;
				default:			/* Yttrium */
					result = 39;
					break;
			}
			break;
		case 'I':
			switch (label[1]) {
				case 'n':			/* Indium */
					result = 49;
					break;
				case 'r':			/* Iridium */
					result = 77;
					break;
				default:			/* Iodine */
					result = 53;
					break;
			}
			break;
		case 'X':					/* Xenon */
					result = 54;
					break;
		case 'E':
			switch (label[1]) {
				case 'u':			/* Europium */
					result = 63;
					break;
				case 'r':			/* Erbium */
					result = 68;
					break;
				case 's':			/* Einsteinium */
					result = 99;
					break;
			}
			break;
		case 'D':
			switch (label[1]) {
				case 'y':/* Dysprosium */
					result = 66;
					break;
				case 'b':	/* Dubnium */
					result = 105;
					break;
				case 's':	//Darmstadtium
					result = 110;
					break;
				default:	//Deuterium
					result = 1;
					break;
			}
			break;
		case 'W':					/* Tungsten */
					result = 74;
					break;
		case 'U':					/* Uranium */
					result = 92;
					break;
		case '*':	/*special atom types for special vectors*/
			switch (label[1]) {
				case 'c':	/*Charge centroids with dipole vectors*/
					if (TestLabel[2]=='B' || TestLabel[2]=='b')
						result = 117;
					else
						result = 116;
					break;
		/*		case 'd':	The next two are not yet implemented
					result = 117;
					break;
				case 'p':
					result = 118;
					break;	*/
				case 'v':	/*arbitrary vectors*/
					result = 119;
					break;
				default:	/*This should only be used for *# cases*/
					if (sscanf((char *)&(label[1]), "%d", &result) != 1) result = -1;
			}
			break;
	}
	return result;
} /* SetAtomType */

/**
 * This function opens the file specified by file_name and copies the contents
 * to a string.
 * @param file_name Name of file to read
 * @param contents String to write contents to
 * @\return True 
*/
bool FileToString(const std::string& file_name,
				  std::string& contents) {

	std::ifstream f(file_name.c_str(), std::ios::in | std::ios::ate);
	if (!f.is_open()) {
		return false;
	}

	// Get file size.
	const std::streamoff size = f.tellg();
	if (size < 0) return false;
	f.seekg(0, std::ios::beg);

	// Read straight into the string; keep only what was actually read.
	contents.assign(static_cast<size_t>(size), '\0');
	f.read(&contents[0], size);
	contents.resize(static_cast<size_t>(f.gcount()));
	f.close();

	return true;

}
