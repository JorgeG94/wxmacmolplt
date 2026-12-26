/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	BasisSet.cpp

	Basis Set classes

	Seperated from other files 4/1998 BMB
*/

#include "Globals.h"
#include "GlobalExceptions.h"
#include "BFiles.h"
#include "LineScan.h"
#include "MyTypes.h"
#include "BasisSet.h"
#include "StringFormat.h"
#include <memory>
#include <string>
#include <math.h>
#include <string.h>
#include <cctype>

//	Basis set related routines

//		Constructor and destructor
BasisSet::BasisSet(long nAtoms, long nShells) {
	Shells.reserve(nShells);
	NumShells = NumFuncs = 0;
	MapLength = nAtoms;
	goodCharges = false;
	BasisMap.reserve(2*nAtoms);
	NuclearCharge.reserve(nAtoms);
	for (long i=0; i<nAtoms; i++) {
		BasisMap.push_back(0);
		BasisMap.push_back(-1);	//clear the basismap
		NuclearCharge.push_back(-1);
	}
}
BasisSet::~BasisSet(void) {
}

long BasisSet::GetNumBasisFuncs(bool UseSphericalHarmonics) const {
	long result;
	if (!UseSphericalHarmonics)
		result = NumFuncs;
	else {
		result=0;
		for (long atom=0; atom<MapLength; atom++) {
			const ShellRange range = AtomShells(atom);
			for (long i=range.first; i<=range.last; i++)
				result += Shells[i].GetNumFuncs(UseSphericalHarmonics);
		}
	}
	return result;
}
void BasisSet::GetShellIndexArray(long * IndexArray) const {
		long i, j, index=0, shell=0;
	for (i=0; i<NumFuncs; i++) IndexArray[i] = -1;
	for (i=0; i<MapLength; i++) {
		const ShellRange range = AtomShells(i);
		for (j=range.first; j<=range.last; j++) {
			IndexArray[shell] = index;
			index += Shells[j].GetNumFuncs(false);
			shell++;
		}
	}
}
void BasisSet::Normalize(bool /*InputNormed*/, bool /*NormOutput*/) {
//Set up the normalization constants: (2/pi)^3/4 * 2^n/n!!
	double SNorm = sqrt(sqrt(pow(2.0/kPi, 3)));
	double PNorm = SNorm*2;
	double DNorm = PNorm*2/sqrt(3.0);
	double FNorm = DNorm*2/sqrt(5.0);
	double GNorm = FNorm*2/sqrt(7.0);
	double HNorm = GNorm*2/sqrt(9.0);
	double INorm = HNorm*2/sqrt(11.0);
	for (long ishell=0; ishell<NumShells; ishell++) {
		float	fExp;
		long	NumPrims;
		short	ShellType = Shells[ishell].ShellType;
		std::vector<float> & NormCoef = Shells[ishell].NormCoef;
		std::vector<float> & InputCoef = Shells[ishell].InputCoef;
		NumPrims = Shells[ishell].NumPrims;
		for (long iprim=0; iprim<NumPrims; iprim++) {
			fExp = Shells[ishell].Exponent[iprim];
			double ExpNorm = sqrt(sqrt(fExp));
			double ExpNorm2 = ExpNorm*ExpNorm;
			ExpNorm *= ExpNorm2;
				//Normalization constant is: [fExp^(n+3/2) 2^(2n+3/2)/(pi^3/2 n!!)]^1/2
				//This factor is correct for functions of the form xx, xxx, etc but is off
				//for the xy, xxy, etc functions which must be multiplied by sqrt3, sqrt5 etc later
			switch (ShellType) {
				case LShell:
					NormCoef[iprim+NumPrims] = (float) (PNorm*ExpNorm*ExpNorm2*InputCoef[iprim+NumPrims]);
					[[fallthrough]];
				case SShell:
					NormCoef[iprim] = (float) (SNorm*ExpNorm*InputCoef[iprim]);
				break;
				case PShell:
					NormCoef[iprim] = (float) (PNorm*ExpNorm*ExpNorm2*InputCoef[iprim]);
				break;
				case DShell:
					NormCoef[iprim] = (float) (DNorm*fExp*ExpNorm*InputCoef[iprim]);
				break;
				case FShell:
					NormCoef[iprim] = (float) (FNorm*fExp*ExpNorm*ExpNorm2*InputCoef[iprim]);
				break;
				case GShell:
					NormCoef[iprim] = (float) (GNorm*fExp*fExp*ExpNorm*InputCoef[iprim]);
				break;
					//These two need to be checked!!!!
				case HShell:
					NormCoef[iprim] = (float) (HNorm*fExp*fExp*ExpNorm*ExpNorm2*InputCoef[iprim]);
					break;
				case IShell:
					NormCoef[iprim] = (float) (INorm*fExp*fExp*fExp*ExpNorm*InputCoef[iprim]);
					break;
			}
		}
	}
}
namespace {
/// Normalization constant of a primitive of angular momentum l (xx, xxx, ...
/// type functions) with the given exponent: the factor BasisSet::Normalize
/// applies to an input coefficient.
double PrimitiveNormalization(int l, double exponent) {
	double norm = sqrt(sqrt(pow(2.0/kPi, 3)));
	for (int i = 1; i <= l; i++) norm *= 2.0/sqrt(2.0*i - 1.0);
	return norm*pow(exponent, (2.0*l + 3.0)/4.0);
}

/// GAMESS shell letter. Spherical and Cartesian shells are written alike:
/// ISPHER in $CONTRL chooses between them.
char ShellLabelFor(short shellType) {
	static const char labels[] = "SPDFGHI";
	if (shellType == LShell || shellType == SHLShell) return 'L';
	if (shellType >= SHSShell) shellType -= SHSShell;
	return (shellType >= 0 && shellType < 7) ? labels[shellType] : '?';
}

/// Contraction coefficient of primitive iprim as GAMESS reads it in $DATA
/// (it applies to a normalized primitive), for the s part of the shell, or
/// for the p part of an L shell when pPart is set.
double InputCoefficient(const BasisShell & shell, long iprim, bool pPart) {
	const long index = pPart ? iprim + shell.NumPrims : iprim;
	if (shell.InputCoef.size() > (size_t) index) return shell.InputCoef[index];
	//Only the normalized coefficients are known: undo the normalization.
	int l = 1;
	if (!pPart) l = (shell.ShellType == LShell) ? 0 : shell.ShellType % SHSShell;
	return shell.NormCoef[index]/PrimitiveNormalization(l, shell.Exponent[iprim]);
}
}

void BasisSet::WriteBasis(BufferFile * File, long AtomNum) const {
	if ((AtomNum < MapLength)&&(AtomNum>=0)) {
		const ShellRange range = AtomShells(AtomNum);
		for (long ishell=range.first; ishell<=range.last; ishell++) {
			const BasisShell & shell = Shells[ishell];
			const char ShellLabel = ShellLabelFor(shell.ShellType);
			File->WriteLine(mmp::Format("    %c %d", ShellLabel, shell.NumPrims), true);
			for (long iprim=0; iprim<shell.NumPrims; iprim++) {
				File->WriteLine(mmp::Format("        %ld %f %f", iprim+1, shell.Exponent[iprim],
					InputCoefficient(shell, iprim, false)), false);
				if (shell.ShellType == LShell) {
					File->WriteLine(mmp::Format(" %f", InputCoefficient(shell, iprim, true)), false);
				}
				File->WriteLine("", true);
			}
		}
	} else {
		File->WriteLine("Error! Basis not defined for this atom!", true);
	}
	File->WriteLine("",true);
}

BasisShell::BasisShell(void) {
	NumPrims = 0;
}
BasisShell::~BasisShell(void) {
}
long BasisShell::GetNumFuncs(bool UseSphericalHarmonics) const {
		//returns the # of functions for the shell based on the shell type
	long ret = 0;
	long type = ShellType;
	if (UseSphericalHarmonics) type += 10;
	switch (type) {
		case LShell:	//L shell
		case SHLShell:
			ret = 4;
		break;
		case SShell:	//S shell
		case SHSShell:
			ret = 1;
		break;
		case PShell:	//P shell
		case SHPShell:
			ret = 3;
		break;
		case DShell:	//D shell
			ret = 6;
		break;
		case FShell:	//F shell
			ret = 10;
		break;
		case GShell:	//G shell
			ret = 15;
		break;
		case HShell:
			ret = 21;
			break;
		case IShell:
			ret = 28;
			break;
		case SHDShell:	//Spherical harmonic D
			ret = 5;
		break;
		case SHFShell:	//Spherical harmonic F
			ret = 7;
		break;
		case SHGShell:	//Spherical harmonic G
			ret = 9;
		break;
		case SHHShell:	//Spherical harmonic H
			ret = 11;
			break;
		case SHIShell:	//Spherical harmonic I
			ret = 13;
			break;
	}
	return ret;
}
//Return the start of the function in the angular momenta list (MINI)
long BasisShell::GetAngularStart(bool UseSphericalHarmonics) const {
	long ret = 0;
	long type = ShellType;
	if (UseSphericalHarmonics) type += 10;
	switch (type) {
		case LShell:	//L shell
		case SHLShell:
			ret = 0;
		break;
		case SShell:	//S shell
		case SHSShell:
			ret = 0;
		break;
		case PShell:	//P shell
		case SHPShell:
			ret = 1;
		break;
		case DShell:	//D shell
		case SHDShell:
			ret = 4;
		break;
		case FShell:	//F shell
			ret = 10;
		break;
		case GShell:	//G shell
			ret = 20;
		break;
		case HShell:
			ret = 35;
			break;
		case IShell:
			ret = 56;
			break;
		case SHFShell:
			ret = 9;
		break;
		case SHGShell:
			ret = 16;
		break;
		case SHHShell:
			ret = 25;
			break;
		case SHIShell:
			ret = 36;
			break;
	}
	return ret;
}
namespace {
// Function labels per shell type, in the order of the angular momentum list. The
// spherical shells carry their own names ("D3z2-r2" and so on).
const char * const kPLabels[] = {
	"Px", "Py", "Pz",
};
const char * const kDLabels[] = {
	"Dx2", "Dy2", "Dz2", "Dxy",
	"Dxz", "Dyz",
};
const char * const kFLabels[] = {
	"Fx3", "Fy3", "Fz3", "Fx2y",
	"Fx2z", "Fxy2", "Fy2z", "Fxz2",
	"Fyz2", "Fxyz",
};
const char * const kGLabels[] = {
	"Gx4", "Gy4", "Gz4", "Gx3y",
	"Gx3z", "Gxy3", "Gy3z", "Gxz3",
	"Gyz3", "Gx2y2", "Gx2z2", "Gy2z2",
	"Gx2yz", "Gxy2z", "Gxyz2",
};
const char * const kHLabels[] = {
	"Hx5", "Hy5", "Hz5", "Hx4y",
	"Hx4z", "Hxy4", "Hy4z", "Hxz4",
	"Hyz4", "Hx3y2", "Hx3z2", "Hx2y3",
	"Hy3z2", "Hx2z3", "Hy2z3", "Hx3yz",
	"Hxy3z", "Hxyz3", "Hx2y2z", "Hx2yz2",
	"Hxy2z2",
};
const char * const kILabels[] = {
	"Ix6", "Iy6", "Iz6", "Ix5y",
	"Ix5z", "Ixy5", "Iy5z", "Ixz5",
	"Iyz5", "Ix4y2", "Ix4z2", "Ix2y4",
	"Iy4z2", "Ix2z4", "Iy2z4", "Ix4yz",
	"Ixy4z", "Ixyz4", "Ix3y3", "Ix3z3",
	"Iy3z3", "Ix3y2z", "Ix3yz2", "Ix2y3z",
	"Ixy3z2", "Ix2yz3", "Ixy2z3", "Ix2y2z2",
};
const char * const kSHDLabels[] = {
	"Dxy", "Dyz", "D3z2-r2", "Dxz",
	"Dx2-y2",
};
const char * const kSHFLabels[] = {
	"Fx3-3xy2", "Fx2z-y2z", "Fx(5z2-r2)", "Fz(5z2-3r2)",
	"Fy(5z2-r2)", "Fxyz", "F3x2y-y3",
};
const char * const kSHGLabels[] = {
	"Gx4+y4-6x2y2", "Gxz(x2-3y2)", "G(x2-y2)(7z2-r2)", "Gxz(7z2-3r2)",
	"G35z4-30z2r2+3r4", "Gyz(7z2-3r2)", "Gxy(7z2-r2)", "Gyz(3x2-y2)",
	"Gxy(x2-y2)",
};
const char * const kSHHLabels[] = {
	"Hx5-10x3y2+5xy4", "Hz(x4+y4-6x2y2)", "H(x3-3xy2)(9z2-r2)", "H(x2-y2)(3z3-zr2)",
	"H21xz4-14xz2r2+xr4", "H63z5-70z3r2+15zr4", "H21yz4-14yz2r2+yr4", "Hxyz(3z3-zr2)",
	"H(3x2y-y3)(9z2-r2)", "Hz(x3y-xy3)", "H5x4y-10x2y3+5y5",
};
const char * const kSHILabels[] = {
	"Ix6-15x4y2+15x2y4-y6", "Ixz(x4+5y4-10x2y2)", "I(x4+y4-6x2y2)(11z2-r2)", "I(x3-3xy2)z(11z2-3r2)",
	"I(x2-y2)(33z4-18z2r2+r4)", "Ixz(33z4-30z2r2+5r4", "I231z6-315z4r2+105z2r4-5r6", "Iyz(33z4-30z2r2+5r4",
	"Ixy(33z4-18z2r2+r4)", "Iz(11z2-3r2)(3x2y-y3)", "Ixy(x2-y2)(11z2-r2)", "Iyz(y4+5x4-10x2y2)",
	"Ixy(3x4-10x2y2+3y4",
};

/// The label for function f of a table, or fallback (the shell letter) when f is
/// outside the table.
template <size_t N>
std::string TableLabel(const char * const (&table)[N], long f, const char * fallback) {
	if (f >= 0 && (size_t) f < N) return table[f];
	return fallback;
}

/// Plain text label of one function of a shell. The shell letter alone is returned
/// for a function number the shell does not have (H and I shells: nothing), and
/// nothing for a shell type that has no labels.
std::string FunctionLabel(long type, long FuncNum) {
	switch (type) {
		case LShell:
		case SShell:
		case SHLShell:
		case SHSShell:
			if (FuncNum == 0) return "S";	//s or s part of an L shell
			return TableLabel(kPLabels, FuncNum - 1, "P");
		case PShell:
		case SHPShell:
			return TableLabel(kPLabels, FuncNum, "P");
		case DShell:
			return TableLabel(kDLabels, FuncNum, "D");
		case FShell:
			return TableLabel(kFLabels, FuncNum, "F");
		case GShell:
			return TableLabel(kGLabels, FuncNum, "G");
		case HShell:
			return TableLabel(kHLabels, FuncNum, "");
		case IShell:
			return TableLabel(kILabels, FuncNum, "");
		case SHDShell:
			return TableLabel(kSHDLabels, FuncNum, "D");
		case SHFShell:
			return TableLabel(kSHFLabels, FuncNum, "F");
		case SHGShell:
			return TableLabel(kSHGLabels, FuncNum, "G");
		case SHHShell:
			return TableLabel(kSHHLabels, FuncNum, "H");
		case SHIShell:
			return TableLabel(kSHILabels, FuncNum, "I");
		default:
			LogMessage("Undefined shell type not implemented in BasisShell::GetLabel");
			return std::string();
	}
}
}
void BasisShell::GetLabel(char * label, short FuncNum, bool UseSphericalHarmonics) const {
	long type = ShellType;
	if (UseSphericalHarmonics) type += 10;
	const std::string text = FunctionLabel(type, FuncNum);
	// The caller supplies the buffer (a Pascal-era char array, see surfaceDlg.cpp);
	// the longest label is 26 characters.
	memcpy(label, text.c_str(), text.size() + 1);
}
//Read in a general basis set from a GAMESS log file
std::unique_ptr<BasisSet> BasisSet::ParseGAMESSBasisSet(BufferFile * Buffer, long NumAtoms,
														const mpAtom * Atoms) {
	long NumShells=0, NextAtom=0, ShellStart=0,
		fShellStart=0, nTotFuncs=0, LinePos, EndPos, iatom, items;
	char	LineText[kMaxLineLength+1];
	Buffer->GetLine(LineText);
	
	Buffer->LocateKeyWord("CONTRACTION COEFFICIENT", 21);
	Buffer->SkipnLines(2);
	long StartPos = Buffer->GetFilePos();
		//go to the end of the basis and get the total # of shells to dimension mem
		//output was changed in June, 2000
	bool ShellsFound = Buffer->LocateKeyWord("TOTAL NUMBER OF BASIS SET SHELLS", 32);
	if (!ShellsFound) ShellsFound = Buffer->LocateKeyWord("TOTAL NUMBER OF SHELLS", 22);
	if (ShellsFound) {
		Buffer->GetLine(LineText);
		LinePos = FindKeyWord(LineText, "=", 1) + 1;
		NumShells = mmp::LongAt(LineText, LinePos).value_or(0);
	} else return NULL;
	if (NumShells<=0) return NULL;	//invalid number of shells
	if (NumAtoms <= 0) return NULL;
	//Owned until returned: the DataErrors below must not leak it
	auto Basis = std::make_unique<BasisSet>(NumAtoms, NumShells);

	Buffer->SetFilePos(StartPos);
	Buffer->SkipnLines(2);	//advance to the first primitive line
//Note the atom label is skipped since it is just a general text string and the
//Basis set is always given in the same order as the coordinates
	//The ishell loop could be a do-while structure, but this ensures
	//that I don't go off the end of the shell array
	for (long ishell=0; ishell<NumShells; ishell++) {
		float	fExp, fCoef1, fCoef2, fCoef3, scrap;
		char	ShellText[10];
		long	fShell, scrapl, NumPrims;
		short	ShellType;
		BasisShell	foo;

		StartPos = Buffer->GetFilePos();
		EndPos = Buffer->FindBlankLine();
		NumPrims = Buffer->GetNumLines(EndPos-StartPos);
		Buffer->GetLine(LineText);
		items = sscanf(LineText, "%ld%5s",&fShell, ShellText);
		if (items != 2) throw DataError();
		switch (ShellText[0]) {
			case 'S':
				ShellType=SShell;
			break;
			case 'P':
				ShellType=PShell;
			break;
			case 'D':
				ShellType=DShell;
			break;
			case 'F':
				ShellType=FShell;
			break;
			case 'G':
				ShellType=GShell;
			break;
			case 'H':
				ShellType=HShell;
				break;
			case 'I':
				ShellType=IShell;
				break;
			case 'L':
				ShellType=LShell;
			break;
			default:
				LogMessage("Unknown shell type encountered, shell label = %s", ShellText);
				throw DataError();
		}
		Basis->Shells.push_back(foo);
		Basis->Shells[ishell].NumPrims = (short) NumPrims;
		Basis->Shells[ishell].ShellType = ShellType;
		std::vector<float> & Exponent = Basis->Shells[ishell].Exponent;
		std::vector<float> & NormCoef = Basis->Shells[ishell].NormCoef;
		std::vector<float> & InputCoef = Basis->Shells[ishell].InputCoef;
		Exponent.reserve(NumPrims);
		if (ShellType >= 0) {
			NormCoef.reserve(NumPrims);
			InputCoef.reserve(NumPrims);
		} else {
			NormCoef.reserve(2*NumPrims);
			InputCoef.reserve(2*NumPrims);
		}
		bool OldStyle = false;
		if (FindKeyWord(LineText, "(", 1) != -1) OldStyle=true;
		for (long iprim=0; iprim<NumPrims; iprim++) {
			InputCoef.push_back(0.0);
			NormCoef.push_back(0.0);
			if (ShellType<0) {
				InputCoef.push_back(0.0);
				NormCoef.push_back(0.0);
			}
			Exponent.push_back(0.0);
		}
		for (long iprim=0; iprim<NumPrims; iprim++) {
			if (ShellType>=0) {
				if (OldStyle) {
					items = sscanf(LineText, "%ld%5s%ld%f%f (%f)",&fShell, ShellText,
						&scrapl, &fExp, &fCoef1, &scrap);
					if (items != 6) throw DataError();
					InputCoef[iprim] = scrap;
				} else {
					items = sscanf(LineText, "%ld%5s%ld%f%f",&fShell, ShellText,
						&scrapl, &fExp, &fCoef1);
					if (items != 5) throw DataError();
					InputCoef[iprim] = fCoef1;
				}
			} else {
				if (OldStyle) {
					items = sscanf(LineText, "%ld%5s%ld%f%f (%f)%f (%f)",&fShell, ShellText,
						&scrapl, &fExp, &fCoef1,&scrap,&fCoef2,&fCoef3);
					if (items != 8) throw DataError();	// before fCoef2, fCoef3 and scrap are used
					NormCoef[iprim+NumPrims] = fCoef2;
					InputCoef[iprim+NumPrims] = fCoef3;
					InputCoef[iprim] = scrap;
				} else {
					items = sscanf(LineText, "%ld%5s%ld%f%f %f",&fShell, ShellText,
						&scrapl, &fExp, &fCoef1,&fCoef2);
					if (items != 6) throw DataError();	// before fCoef2 is used
					NormCoef[iprim+NumPrims] = fCoef2;	//This is not normalized, but we take care of that later
					InputCoef[iprim+NumPrims] = fCoef2;
					InputCoef[iprim] = fCoef1;
				}
			}
			Exponent[iprim] = fExp;
			NormCoef[iprim] = fCoef1;
//Coefficients are already normalized when read in from in front of parenthesis
//so this code is unneeded but might be useful in the future
	/*		ExpNorm = sqrt(sqrt(fExp));
			ExpNorm2 = ExpNorm*ExpNorm;
			ExpNorm *= ExpNorm2;
				//Normalization constant is: [fExp^(n+3/2) 2^(2n+3/2)/(pi^3/2 n!!)]^1/2
				//This factor is correct for functions of the form xx, xxx, etc but is off
				//for the xy, xxy, etc functions which must be multiplied by sqrt3, sqrt5 etc later
			switch (ShellType) {
				case -1:	//L shells
					NormCoef[iprim+NumPrims] = fCoef2*PNorm*ExpNorm*ExpNorm2;
				case 0:		//S shell
					NormCoef[iprim] *= SNorm*ExpNorm;
				break;
				case 1:		//P shell
					NormCoef[iprim] *= PNorm*ExpNorm*ExpNorm2;
				break;
				case 2:		//D shell
					NormCoef[iprim] *= DNorm*fExp*ExpNorm;
				break;
				case 3:		//F shell
					NormCoef[iprim] *= FNorm*fExp*ExpNorm*ExpNorm2;
				break;
				case 4:		//G shell
					NormCoef[iprim] *= GNorm*fExp*fExp*ExpNorm;
				break;
			}*/
			Buffer->GetLine(LineText);
		}
		StartPos = Buffer->GetFilePos();
		Buffer->GetLine(LineText);
		Buffer->SetFilePos(StartPos);
		long iscanerr = sscanf(LineText, "%ld %5s %ld %f (%f) ",&scrapl, ShellText,
			&scrapl, &fExp, &scrap);
		nTotFuncs += Basis->Shells[ishell].GetNumFuncs(false);
		Basis->NumShells++;
		if (iscanerr<3) {//Found next atom label so tidy up the current atom
			Buffer->SkipnLines(2);	//Skip Atom label and blank line
			long nGotShells = ishell-ShellStart+1;
			long nMappedAtoms = (fShell-fShellStart-nGotShells)/nGotShells + 1;
			Basis->NumFuncs += nMappedAtoms*nTotFuncs;
			//skip over any MM atoms since they aren't included in the basis
			while ((NextAtom < NumAtoms) && Atoms[NextAtom].IsSIMOMMAtom()) NextAtom++;
			//A basis that names more atoms than the molecule has cannot be mapped
			if (nMappedAtoms > NumAtoms - NextAtom) {
				return NULL;
			}
			nTotFuncs = 0;	//reset the function counter for the next atom
			for (iatom=0; iatom<nMappedAtoms; iatom++) {
				Basis->BasisMap[2*NextAtom] = ShellStart;
				Basis->BasisMap[2*NextAtom+1] = ishell;
				NextAtom++;
			}
			ShellStart = ishell+1;
			fShellStart = fShell;
		}
		if (fShell >= NumShells) break;
	}
	return Basis;
} /*ParseGAMESSBasisSet*/

#include <iostream>
/// The overlap of the contracted function with itself, for coefficients of normalized primitives of
/// angular momentum l.
static double ContractionNorm(int l, const std::vector<float> & exponents,
							  const std::vector<double> & coefficients) {
	double norm = 0.0;
	for (size_t i = 0; i < coefficients.size(); i++) {
		for (size_t j = 0; j < coefficients.size(); j++) {
			const double a = exponents[i], b = exponents[j];
			norm += coefficients[i] * coefficients[j] * pow(2.0 * sqrt(a * b) / (a + b), l + 1.5);
		}
	}
	return norm;
}
void BasisSet::NormalizeMolDenContractions(bool primitivesIncluded) {
	for (BasisShell & shell : Shells) {
		if (shell.ShellType < SShell || shell.ShellType > IShell) continue; // sp shells
		const int l = shell.ShellType;
		std::vector<double> coefficients(shell.InputCoef.begin(), shell.InputCoef.end());
		if (fabs(ContractionNorm(l, shell.Exponent, coefficients) - 1.0) < 1.0e-3) continue;
		if (primitivesIncluded) {
			// Only the dependence on the exponent matters: the constant follows from the norm.
			for (size_t i = 0; i < coefficients.size(); i++)
				coefficients[i] /= pow(shell.Exponent[i], (2.0 * l + 3.0) / 4.0);
		}
		const double norm = ContractionNorm(l, shell.Exponent, coefficients);
		if (!(norm > 0.0)) continue;
		for (size_t i = 0; i < coefficients.size(); i++)
			shell.InputCoef[i] = static_cast<float>(coefficients[i] / sqrt(norm));
	}
}
bool BasisSet::ReadMolDenBasisSet(BufferFile * Buffer, long NumAtoms) {
	bool result = true;
//	bool use5D=false, use7F=false, use10G=false;
	char	LineText[kMaxLineLength];
	long	shellCount = 0;
	
	Buffer->SkipnLines(1);
	for (int i=0; i<NumAtoms; i++) {
		long shellStart = shellCount;
		Buffer->GetLine(LineText);
		if (mmp::LongAt(LineText, 0) != (i + 1))
			return false; //incorrect order? Need to log a message...
		Buffer->GetLine(LineText);
		while (!IsBlank(LineText)) {
			char	token[kMaxLineLength];
			int		numPrims;
			if (sscanf(LineText, "%s %d", token, &numPrims) == 2) {
				short	ShellType;
				if (strlen(token) == 1) {
					switch (toupper(token[0])) {
						case 'S':
							ShellType = SShell;
							break;
						case 'P':
							ShellType = PShell;
							break;
						case 'D':
							ShellType = DShell;
							break;
						case 'F':
							ShellType = FShell;
							break;
						case 'G':
							ShellType = GShell;
							break;
						case 'H':
							ShellType = HShell;
							break;
						case 'I':
							ShellType = IShell;
							break;
						default:
							LogMessage("Unknown shell type encountered, shell label = %s", token);
							return false; //invalid type
					}
				} else if (strlen(token) == 2) {
					if ((toupper(token[0])=='S')&&(toupper(token[1])=='P'))
						ShellType = -1;
					else return false;
				} else return false; //invalid shell type
				if (numPrims <= 0) return false;
				
				BasisShell t;
				Shells.push_back(t);
				Shells[shellCount].NumPrims = (short) numPrims;
				Shells[shellCount].ShellType = ShellType;
				std::vector<float> & Exponent = Shells[shellCount].Exponent;
				std::vector<float> & NormCoef = Shells[shellCount].NormCoef;
				std::vector<float> & InputCoef = Shells[shellCount].InputCoef;
				Exponent.reserve(numPrims);
				if (ShellType >= 0) {
					NormCoef.reserve(numPrims);
					InputCoef.reserve(numPrims);
				} else {
					NormCoef.reserve(2*numPrims);
					InputCoef.reserve(2*numPrims);
				}
				for (long iprim=0; iprim<numPrims; iprim++) {
					InputCoef.push_back(0.0);
					NormCoef.push_back(0.0);
					if (ShellType<0) {
						InputCoef.push_back(0.0);
						NormCoef.push_back(0.0);
					}
					Exponent.push_back(0.0);
				}
				for (long iprim=0; iprim<numPrims; iprim++) {
					float	fexp, fcoef, fcoefp;
					Buffer->GetLine(LineText);
					ConvertExponentStyle(LineText);
					if (ShellType >= 0) {
						if (sscanf(LineText, "%f %f", &fexp, &fcoef) != 2) return false;
					} else {
						if (sscanf(LineText, "%f %f %f", &fexp, &fcoef, &fcoefp) == 3) {
							InputCoef[iprim+numPrims] = fcoefp;
						} else return false;
					}
					Exponent[iprim] = fexp;
					InputCoef[iprim] = fcoef;
				}
				NumFuncs += Shells[shellCount].GetNumFuncs(false);
				NumShells ++;
				shellCount ++;
			} else return false;
			Buffer->GetLine(LineText);
		}
		BasisMap[2*i] = shellStart;
		BasisMap[2*i+1] = shellCount - 1;
	}
	return result;
}
