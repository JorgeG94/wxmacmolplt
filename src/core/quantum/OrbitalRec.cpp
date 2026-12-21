/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	OrbitalRec.cpp

	The OrbitalRec class: construction, resizing, reading vectors and
	occupancies, rotation. Split out of orbitals.cpp.
*/

#include "Globals.h"
#include "Progress.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BasisSet.h"
#include "GlobalExceptions.h"
#include "SurfaceTypes.h"
#include "WorkerThread.h"
#include "Math3D.h"
#include <stdio.h>
#include <string.h>
#include <iostream>
#include "OrbitalsInternal.h"
#include <algorithm>
#include <cmath>


//	Orbital class functions
//		Constructors and destructor
OrbitalRec::OrbitalRec(long nAlphaOrbs, long nBetaOrbs, long nBasis) {
	if (nAlphaOrbs>0) {
		Vectors.resize(nAlphaOrbs*nBasis);
		Energy.resize(nAlphaOrbs);
		SymType.resize(nAlphaOrbs*5);
	}
	if (nBetaOrbs > 0) {
		VectorsB.resize(nBetaOrbs*nBasis);
		EnergyB.resize(nBetaOrbs);
		SymTypeB.resize(nBetaOrbs*5);
	}
	NumAlphaOrbs = nAlphaOrbs;
	NumBetaOrbs = nBetaOrbs;
	NumOccupiedAlphaOrbs = NumOccupiedBetaOrbs = 0;
	StartingOffset = 0;
	NumBasisFunctions = nBasis;
	OrbitalType = unknownOrbitalType;
	BaseWavefunction = unknownWavefunction;
}
OrbitalRec::OrbitalRec(BufferFile *Buffer, long code, long length) {
		//copy the data from the buffer
	NumOccupiedAlphaOrbs = NumOccupiedBetaOrbs = 0;
	NumBasisFunctions = 0;
	StartingOffset = 0;
	OrbitalType = unknownOrbitalType;
	BaseWavefunction = unknownWavefunction;

		long total = 0, OldOrbType;
	if (code == 1) {
		total = Buffer->BufferSkip(8*sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&NumAlphaOrbs), sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&NumBetaOrbs), sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&OldOrbType), sizeof(long));
	} else if (code == 11) {
		total = Buffer->Read(reinterpret_cast<char *>(&NumAlphaOrbs), sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&NumBetaOrbs), sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&OldOrbType), sizeof(long));
	} else if (code == 12) {
		total = Buffer->Read(reinterpret_cast<char *>(&NumAlphaOrbs), sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&NumBetaOrbs), sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&BaseWavefunction), sizeof(long));
		total += Buffer->Read(reinterpret_cast<char *>(&OrbitalType), sizeof(long));
	} else throw DataError();
	Buffer->BufferSkip(length - total);
	if ((code==1)||(code==11)) {	//convert old OrbType to separate variables
		BaseWavefunction = RHF;
		OrbitalType = OptimizedOrbital;
		switch (BaseWavefunction) {
			case 2:
				BaseWavefunction = UHF;
			break;
			case 3:
				BaseWavefunction = ROHF;
			break;
			case 4:
				BaseWavefunction = GVB;
			break;
			case 5:
				BaseWavefunction = MCSCF;
			break;
			case 6:
				BaseWavefunction = CI;
			break;
			case 7:
				BaseWavefunction = RHFMP2;
				OrbitalType = NaturalOrbital;
			break;
			case 8:
				BaseWavefunction = UHF;
				OrbitalType = NaturalOrbital;
			break;
			case 9:
				BaseWavefunction = MCSCF;
				OrbitalType = NaturalOrbital;
			break;
			default:
				BaseWavefunction = RHF;
		}
	}
}
//Resizes v to n elements: the first min(old size, n) are kept, new ones are zero. A vector that
//shrinks gives its memory back, as the exact-size arrays it replaces did (ReadVecGroup shrinks
//the vectors to the occupied orbitals).
template <typename T>
static void ResizeExact(std::vector<T> & v, long n) {
	const size_t newSize = (n > 0) ? (size_t) n : 0;
	const bool shrinks = newSize < v.size();
	v.resize(newSize);
	if (shrinks) v.shrink_to_fit();
}
void OrbitalRec::ReSize(long nAlphaOrbs, long nBetaOrbs) {
	//You can adjust the # of vectors, but not the # of basis functions
	if (NumBasisFunctions == 0) {//This shouldn't happen
		return;
	}
	if (NumAlphaOrbs != nAlphaOrbs) {	//Need to change the size of the alpha arrays
		if (nAlphaOrbs <= 0) {
			Vectors = {};
			Energy = {};
			SymType = {};
		} else {
			ResizeExact(Vectors, nAlphaOrbs*NumBasisFunctions);
			if (!Energy.empty()) ResizeExact(Energy, nAlphaOrbs);
			if (!SymType.empty()) {	//MC natural orbitals don't have sym labels
				ResizeExact(SymType, nAlphaOrbs*5);
			}
		}
		NumAlphaOrbs = nAlphaOrbs;
	}
	if (NumBetaOrbs != nBetaOrbs) {	//Need to change the size of the beta arrays
		if (nBetaOrbs <= 0) {
			VectorsB = {};
			EnergyB = {};
			SymTypeB = {};
		} else {
			ResizeExact(VectorsB, nBetaOrbs*NumBasisFunctions);
			if (!EnergyB.empty()) ResizeExact(EnergyB, nBetaOrbs);
			if (!SymTypeB.empty()) {
				ResizeExact(SymTypeB, nBetaOrbs*5);
			}
		}
		NumBetaOrbs = nBetaOrbs;
	}
}
const char * OrbitalRec::getOrbitalTypeText(void) const {
	switch (getOrbitalType()) {
		case OptimizedOrbital:
			if (getOrbitalWavefunctionType() == MCSCF)
				return "MCSCF Optimized Orbitals";
			else
				return "Molecular EigenVectors";
			break;
			
		case NaturalOrbital:
			switch (getOrbitalWavefunctionType()) {
				case UHF:
					return "UHF Natural Orbitals";
					break;
				case GVB:
					return "Overlapping GVB Pair";
					break;
				case MCSCF:
					return "MCSCF Natural Orbitals";
					break;
				case CI:
					return "CI Natural Orbitals";
					break;
				case RHFMP2:
					return "RMP2 Natural Orbitals";
					break;
				case TDDFT:
					return "TD-DFT Natural Orbitals";
					break;
				case EOM_CC:
					return "EOM-CC Natural Orbitals";
					break;
				default:
					return "Natural Orbitals";
			}
			break;
			
		case LocalizedOrbital:
			return "Localized Orbitals";
			break;
		case OrientedLocalizedOrbital:
			return "Oriented Localized Orbitals";
			break;
		case NonOrthogonalSVDLocalizedOrbital:
			return "Nonorthogonal SVD Localized Orbitals";
			break;
		case PPASVDLocalizedOrbital:
			return "PPA SVD Localized Orbitals";
			break;
		case SVDExternalLocalizedOrbital:
			return "SVD External Localized Orbitals";
			break;
		case SplitQAExternalLocalizedOrbital:
			return "SplitQA Localized Orbitals";
			break;
		case OrderedExternalLocalizedOrbital:
			return "Ordered External Localized Orbitals";
			break;
		case GuessOrbital:
			return "Initial Guess Orbitals";
			break;
		case DiabaticMolecularOrbital:
			return "CAS-SCF Diabatic Molecular Orbitals";
			break;
		case VB2000VBOrbital:
			return "VB2000 Valence Bond Orbitals";
		case VB2000InitialOrbital:
			return "VB2000 Initial Orbitals";
		case VB2000LocalizedMolecularOrbital:
			return "VB2000 Localized Molecular Orbitals";
		case VB2000MolecularOrbital:
			return "VB2000 Molecular Orbitals";
		default:
			LogMessage("Unhandled orbital type in GetOrbitalTypeText");
			break;
	}
	return "Molecular Orbitals";
}
//		IO routines
//Call with the file positioned to the $Vec line
void OrbitalRec::ReadVecGroup(BufferFile * Buffer, const long & NumBasisFuncs, const TypeOfWavefunction & Type) {
		char	Line[kMaxLineLength], itext[4], jtext[4];
	TypeOfOrbital OrbType=unknownOrbitalType;
//Read $vec label lines
	NumBasisFunctions = NumBasisFuncs;
	long VecPos = Buffer->GetFilePos() - 2;
	Buffer->BackupnLines(3);
	long back3Pos = Buffer->GetFilePos();
		//scan the up to 3 lines
	while (VecPos - Buffer->GetFilePos() > 0) {
		Buffer->GetLine(Line);	//actually looking for $end from a previous group
		if (-1 < FindKeyWord(Line, "$END", 4))
			back3Pos = Buffer->GetFilePos();
	}
	long LabelLength = VecPos - back3Pos + 2;
	if (LabelLength > 1) {
		Label.assign(LabelLength-1, '\0');
		Buffer->SetFilePos(back3Pos);
		Buffer->Read(&Label[0], LabelLength-1);	//note: buffer position should be back at $vec
		
		//Attempt to parse the Label for keywords to indicate the wavefunction and type of vectors
		if (-1 < FindKeyWord(Line, "VB2000 VB ORBITALS", 17))
			OrbType = VB2000VBOrbital;
		else if (-1 < FindKeyWord(Line, "VB2000 INITIAL ORBITALS", 22))
			OrbType = VB2000InitialOrbital;
		else if (-1 < FindKeyWord(Line, "VB2000 LMOS", 11))
			OrbType = VB2000LocalizedMolecularOrbital;
		else if (-1 < FindKeyWord(Line, "VB2000 MOS", 10))
			OrbType = VB2000MolecularOrbital;
	}
//read in the vectors in the GAMESS format (I2,I3,5E15.8)
	Buffer->SetFilePos(VecPos+2);
	Buffer->GetLine(Line);	//confirm position of $vec
	if (-1 >= FindKeyWord(Line, "$VEC", 4)) throw DataError();
		long ivec, nVec, nOrbs,n, nAlpha=0, nBeta=0, nScan, nLine, OrbCount;
		int	i,j,linevec;
	std::vector<float> * Target = &Vectors;

	for (int iPass=0; iPass<2; iPass++) {
		if (Target->empty()) throw MemoryError();
		float * Vector = Target->data();
		nOrbs = 0;
		nVec = 0;
		OrbCount = 0;
		for (; nOrbs<NumBasisFuncs; nOrbs++) {	//loop over orbitals, can be up to NumBasisFuncs
			nLine = 1;							//but may be limited to Occupied Orbs
			Buffer->GetLine(Line); n=5; linevec=0;
				//If we have hit a $end then terminate
			if (-1<FindKeyWord(Line, "$END", 4)) break;
			OrbCount++;
			if (OrbCount>99) OrbCount = 0;	//Account for the fact that GAMESS doesn't correctly punch orb # when > 100 (%2d)
			itext[0] = Line[0]; itext[1]=Line[1]; itext[2]='\0';
			jtext[0] = Line[2]; jtext[1]=Line[3]; jtext[2]=Line[4]; jtext[3]='\0';
			nScan = sscanf(itext, "%d", &i);
			nScan += sscanf(jtext, "%d", &j);
				//The above 4 lines accomplish the following correctly since scanf consumes leading whitespace
	//		nScan = sscanf(Line, "%2d%3d", &i,&j);
			if ((i!=OrbCount)&&(i==1)) break;	//Reached start of beta set of UHF orbs
			if ((i!=OrbCount)||(j!=nLine)||(nScan!=2)) throw DataError();
			for (ivec=0; ivec<NumBasisFuncs; ivec++) {	//Loop over components of orbitals vector, must be NumBasisFuncs long
				if(linevec>=5) {	//5 values per line
					Buffer->GetLine(Line); n=5; linevec=0; nLine++;
					if (nLine>999) nLine = 0;	//That's a big vec!
					itext[0] = Line[0]; itext[1]=Line[1]; itext[2]='\0';
					jtext[0] = Line[2]; jtext[1]=Line[3]; jtext[2]=Line[4]; jtext[3]='\0';
					nScan = sscanf(itext, "%d", &i);
					nScan += sscanf(jtext, "%d", &j);
					if ((i!=OrbCount)||(j!=nLine)||(nScan!=2)) throw DataError();
				}
				nScan = sscanf(&(Line[n]), "%15e", &(Vector[nVec]));
				if (nScan!=1) throw DataError();
				n+=15;
				nVec++;
				linevec++;
			}
		}
		if ((Type!=1)&&(iPass==0)) {
			nAlpha = nOrbs;
		} else nBeta = nOrbs;
		if (Type == UHF) {
			Target = &VectorsB;
			if (nOrbs < NumBasisFuncs) Buffer->BackupnLines(1);
		} else iPass++;
	}
// resize in case only the occupied orbs were present
	ReSize(nAlpha, nBeta);
	setOrbitalWavefunctionType(Type);
	if ((Type == UHF)&&(-1 < FindKeyWord(Label.c_str(), "UHF NATURAL ORBITALS", 20))) {
		Buffer->SetFilePos(VecPos);
		ReadUHFVECOccupancies(*Buffer);
	}
	if (Type != 1) {
		Energy = {};
		SymType = {};
	}
	if (Type != 0) {
		EnergyB = {};
		SymTypeB = {};
	}
	setOrbitalType(OrbType);
}
//This function must be called at the start of the $VEC line
void OrbitalRec::ReadUHFVECOccupancies(BufferFile & Buffer) {
	long VecPos = Buffer.GetFilePos();
	long expected = (NumAlphaOrbs/8) + 6;
	Buffer.BackupnLines(expected);
	
	if (Buffer.LocateKeyWord("UHF OCCUPATION NUMBERS", 22, VecPos)) {
		OrbOccupation.assign((NumAlphaOrbs > 0) ? (size_t) NumAlphaOrbs : 0, 0.0f);
		Buffer.SkipnLines(1);
		
		long lineocc=0, linepos=0;
		int	nChar;
		char	Line[kMaxLineLength];
		Buffer.GetLine(Line);
		for (long i=0; i<NumAlphaOrbs; i++) {
			if (lineocc>=8) {//should be 8 values per line
				Buffer.GetLine(Line);
				lineocc=0;
				linepos=0;
			}
			int nScan = sscanf(&(Line[linepos]), "%f%n", &(OrbOccupation[i]), &nChar);
			if (nScan!=1) throw DataError();
			linepos += nChar;
			lineocc++;
		}
		setOrbitalType(NaturalOrbital);
	}
}
void OrbitalRec::setLabel(const char * str) {
	if (str) Label = str;
	else Label.clear();
}
namespace {

/// One Cartesian function x^a y^b z^c of a d, f, g, h or i shell, and the
/// factor MO amplitude code multiplies it by: an MO coefficient c stands for the
/// polynomial term weight*c*x^a y^b z^c (see CalculateMOAmplitude).
struct CartesianFunction {
	int px, py, pz;
	double weight;
};

/// The functions of one shell type in the order the MO vectors store them.
struct CartesianShellLayout {
	int angularMomentum;
	std::vector<CartesianFunction> functions;
	/// Index of the function with the given powers, by (px, py) since pz follows from the degree.
	std::vector<int> index;

	int IndexOf(int px, int py) const {return index[static_cast<size_t>(px * (angularMomentum + 1) + py)];}
};

CartesianShellLayout MakeLayout(int l, const std::vector<CartesianFunction> & functions) {
	CartesianShellLayout layout;
	layout.angularMomentum = l;
	layout.functions = functions;
	layout.index.assign(static_cast<size_t>((l + 1) * (l + 1)), -1);
	for (size_t i = 0; i < functions.size(); i++)
		layout.index[static_cast<size_t>(functions[i].px * (l + 1) + functions[i].py)] = static_cast<int>(i);
	return layout;
}

/// The layouts for l = 2..6. The order and weights are those of CalculateMOAmplitude.
const std::vector<CartesianShellLayout> & CartesianLayouts() {
	static const std::vector<CartesianShellLayout> layouts = [] {
		const double s3 = std::sqrt(3.0), s5 = std::sqrt(5.0), s7 = std::sqrt(7.0), s11 = std::sqrt(11.0);
		std::vector<CartesianShellLayout> result;
		result.push_back(MakeLayout(2, {
			{2,0,0,1}, {0,2,0,1}, {0,0,2,1},
			{1,1,0,s3}, {1,0,1,s3}, {0,1,1,s3}}));
		result.push_back(MakeLayout(3, {
			{3,0,0,1}, {0,3,0,1}, {0,0,3,1},
			{2,1,0,s5}, {2,0,1,s5}, {1,2,0,s5}, {0,2,1,s5}, {1,0,2,s5}, {0,1,2,s5},
			{1,1,1,s5*s3}}));
		result.push_back(MakeLayout(4, {
			{4,0,0,1}, {0,4,0,1}, {0,0,4,1},
			{3,1,0,s7}, {3,0,1,s7}, {1,3,0,s7}, {0,3,1,s7}, {1,0,3,s7}, {0,1,3,s7},
			{2,2,0,s7*s5/s3}, {2,0,2,s7*s5/s3}, {0,2,2,s7*s5/s3},
			{2,1,1,s7*s5}, {1,2,1,s7*s5}, {1,1,2,s7*s5}}));
		result.push_back(MakeLayout(5, {
			{5,0,0,1}, {0,5,0,1}, {0,0,5,1},
			{4,1,0,3}, {4,0,1,3}, {1,4,0,3}, {0,4,1,3}, {1,0,4,3}, {0,1,4,3},
			{3,2,0,3*s7/s3}, {3,0,2,3*s7/s3}, {2,3,0,3*s7/s3}, {0,3,2,3*s7/s3}, {2,0,3,3*s7/s3}, {0,2,3,3*s7/s3},
			{3,1,1,3*s7}, {1,3,1,3*s7}, {1,1,3,3*s7},
			{2,2,1,3*s7*s5/s3}, {2,1,2,3*s7*s5/s3}, {1,2,2,3*s7*s5/s3}}));
		result.push_back(MakeLayout(6, {
			{6,0,0,1}, {0,6,0,1}, {0,0,6,1},
			{5,1,0,s11}, {5,0,1,s11}, {1,5,0,s11}, {0,5,1,s11}, {1,0,5,s11}, {0,1,5,s11},
			{4,2,0,s11*s3}, {4,0,2,s11*s3}, {2,4,0,s11*s3}, {0,4,2,s11*s3}, {2,0,4,s11*s3}, {0,2,4,s11*s3},
			{4,1,1,s11*3}, {1,4,1,s11*3}, {1,1,4,s11*3},
			{3,3,0,s11*s3*s7/s5}, {3,0,3,s11*s3*s7/s5}, {0,3,3,s11*s3*s7/s5},
			{3,2,1,s11*s3*s7}, {3,1,2,s11*s3*s7}, {2,3,1,s11*s3*s7}, {1,3,2,s11*s3*s7}, {2,1,3,s11*s3*s7}, {1,2,3,s11*s3*s7},
			{2,2,2,s11*s5*s7}}));
		return result;
	}();
	return layouts;
}

/**
 * Rotation of the Cartesian d to i shells under one coordinate rotation.
 *
 * Rotating the coordinates, x_i = sum_k R[i][k] x'_k, turns the polynomial
 * sum weight*c*x^a y^b z^c of a shell into a polynomial of the same degree in
 * x'. Row m of the matrix of a shell holds the expansion of monomial m in the
 * monomials of x', so the new polynomial coefficients are the old ones times
 * that matrix. Building it by repeated multiplication with the linear forms
 * (R[0][.], R[1][.], R[2][.]) keeps the cost small (at most 28 x 28).
 */
class CartesianShellRotation {
public:
	explicit CartesianShellRotation(const Matrix4D rotation) {
		for (const CartesianShellLayout & layout : CartesianLayouts())
			matrices[layout.angularMomentum - 2] = BuildMatrix(layout, rotation);
	}
	/// Rotates the coefficients (in place) of one shell of angular momentum l (2 to 6).
	void Rotate(int l, float * coefficients) const {
		const CartesianShellLayout & layout = CartesianLayouts()[static_cast<size_t>(l - 2)];
		const std::vector<double> & matrix = matrices[l - 2];
		const size_t n = layout.functions.size();
		std::vector<double> polynomial(n);
		for (size_t m = 0; m < n; m++) polynomial[m] = layout.functions[m].weight * coefficients[m];
		for (size_t target = 0; target < n; target++) {
			double sum = 0.0;
			for (size_t m = 0; m < n; m++) sum += polynomial[m] * matrix[m * n + target];
			coefficients[target] = static_cast<float>(sum / layout.functions[target].weight);
		}
	}
private:
	std::vector<double> matrices[5];

	/// Dense polynomial of a fixed degree in x', y', z' indexed by the powers of x' and y'.
	static std::vector<double> BuildMatrix(const CartesianShellLayout & layout, const Matrix4D rotation) {
		const int l = layout.angularMomentum;
		const size_t n = layout.functions.size();
		const size_t width = static_cast<size_t>(l + 1);
		std::vector<double> matrix(n * n, 0.0);
		for (size_t m = 0; m < n; m++) {
			const CartesianFunction & f = layout.functions[m];
			const int factors[3] = {f.px, f.py, f.pz};
			std::vector<double> poly(width * width, 0.0);
			poly[0] = 1.0;
			int degree = 0;
			for (int axis = 0; axis < 3; axis++) {
				for (int rep = 0; rep < factors[axis]; rep++) {
					std::vector<double> next(width * width, 0.0);
					for (int qx = 0; qx <= degree; qx++) {
						for (int qy = 0; qx + qy <= degree; qy++) {
							const double value = poly[static_cast<size_t>(qx) * width + qy];
							if (value == 0.0) continue;
							next[static_cast<size_t>(qx + 1) * width + qy] += value * rotation[axis][0];
							next[static_cast<size_t>(qx) * width + qy + 1] += value * rotation[axis][1];
							next[static_cast<size_t>(qx) * width + qy] += value * rotation[axis][2];
						}
					}
					poly.swap(next);
					degree++;
				}
			}
			for (int qx = 0; qx <= l; qx++)
				for (int qy = 0; qx + qy <= l; qy++)
					matrix[m * n + static_cast<size_t>(layout.IndexOf(qx, qy))] = poly[static_cast<size_t>(qx) * width + qy];
		}
		return matrix;
	}
};

/// Rotates the p functions (three coefficients) as a vector.
void RotatePFunctions(const Matrix4D rotation, float * coefficients) {
	CPoint3D PVec, resultVec;
	PVec.x = coefficients[0];
	PVec.y = coefficients[1];
	PVec.z = coefficients[2];
	Rotate3DOffset(rotation, PVec, &resultVec);
	coefficients[0] = resultVec.x;
	coefficients[1] = resultVec.y;
	coefficients[2] = resultVec.z;
}

/// Rotates the coefficients of one orbital in place.
void RotateOrbital(const Matrix4D rotation, const CartesianShellRotation & shells, const BasisSet & basis,
		long numAtoms, float * MOVector) {
	long ivec = 0;
	for (long iatom=0; iatom<numAtoms; iatom++) {
		if (iatom >= basis.MapLength) break;
		const ShellRange shellRange = basis.AtomShells(iatom);
		for (long ishell=shellRange.first; ishell<=shellRange.last; ishell++) {
			switch (basis.Shells[ishell].ShellType) {
				case SShell:	//No rotation needed!
					ivec++;
				break;
				case LShell:	//The s part is unchanged, then the p part
					ivec++;
					RotatePFunctions(rotation, &MOVector[ivec]);
					ivec += 3;
				break;
				case PShell:
					RotatePFunctions(rotation, &MOVector[ivec]);
					ivec += 3;
				break;
				case DShell:
					shells.Rotate(2, &MOVector[ivec]);
					ivec += 6;
				break;
				case FShell:
					shells.Rotate(3, &MOVector[ivec]);
					ivec += 10;
				break;
				case GShell:
					shells.Rotate(4, &MOVector[ivec]);
					ivec += 15;
				break;
				case HShell:
					shells.Rotate(5, &MOVector[ivec]);
					ivec += 21;
				break;
				case IShell:
					shells.Rotate(6, &MOVector[ivec]);
					ivec += 28;
				break;
			}
		}
	}
}

} // namespace

void OrbitalRec::RotateVectors(Matrix4D rotationMatrix, BasisSet * Basis, long NumAtoms) {
	const CartesianShellRotation shells(rotationMatrix);
	const long NumBasisFuncs = Basis->GetNumBasisFuncs(false);
	std::vector<float> * const sets[2] = {&Vectors, &VectorsB};
	const long numOrbs[2] = {NumAlphaOrbs, NumBetaOrbs};
	for (int j=0; j<2; j++) {
		if (sets[j]->empty()) continue;
		for (long i=0; i<numOrbs[j]; i++)
			RotateOrbital(rotationMatrix, shells, *Basis, NumAtoms, sets[j]->data() + i*NumBasisFuncs);
	}
}
//Call to exchange the alpha/beta or natural/optimized orbital sets
void OrbitalRec::ExchangeVectors(void) {
	Vectors.swap(VectorsB);
	Energy.swap(EnergyB);
	OrbOccupation.swap(OrbOccupationB);
	SymType.swap(SymTypeB);
	long templ = NumAlphaOrbs;
	NumAlphaOrbs = NumBetaOrbs;
	NumBetaOrbs = templ;
}
void OrbitalRec::SetOccupancy(float * Occ, long numVec) {
	OrbOccupationB = {};
	OrbOccupation.assign(Occ, Occ + ((numVec > 0) ? numVec : 0));
}
void OrbitalRec::SetOrbitalOccupancy(const long & alpha, const long & beta) {
	if ((alpha >= 0)&&(alpha <= (NumAlphaOrbs+StartingOffset))) NumOccupiedAlphaOrbs = alpha;
		//The following doesn't guarentee the beta value is within the limits, but there
		//should never be more beta orbitals than alpha, but ROHF wavefunctions have only
		//one set of vectors, yet have separate occupaction counts.
	if ((beta >= 0)&&(beta <= (std::max(NumAlphaOrbs, NumBetaOrbs)+StartingOffset))) NumOccupiedBetaOrbs = beta;
}
bool OrbitalRec::TotalDensityPossible(void) const {
	return (((getNumOccupiedAlphaOrbitals() > 0)||
			(!OrbOccupation.empty()))&&(StartingOffset<=0));	//Is this a good enough test?
}
