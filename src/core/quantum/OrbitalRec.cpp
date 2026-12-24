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
#include <array>
#include <map>

//	Orbital class functions
//		Constructors and destructor
OrbitalRec::OrbitalRec(long nAlphaOrbs, long nBetaOrbs, long nBasis) {
	if (nAlphaOrbs>0) {
		Vectors.resize(nAlphaOrbs*nBasis);
		Energy.resize(nAlphaOrbs);
		SymType.resize(nAlphaOrbs);
	}
	if (nBetaOrbs > 0) {
		VectorsB.resize(nBetaOrbs*nBasis);
		EnergyB.resize(nBetaOrbs);
		SymTypeB.resize(nBetaOrbs);
	}
	NumAlphaOrbs = nAlphaOrbs;
	NumBetaOrbs = nBetaOrbs;
	NumOccupiedAlphaOrbs = NumOccupiedBetaOrbs = 0;
	StartingOffset = 0;
	NumBasisFunctions = nBasis;
	OrbitalType = TypeOfOrbital::unknownOrbitalType;
	BaseWavefunction = TypeOfWavefunction::unknownWavefunction;
}
OrbitalRec::OrbitalRec(BufferFile *Buffer, long code, long length) {
		//copy the data from the buffer
	NumOccupiedAlphaOrbs = NumOccupiedBetaOrbs = 0;
	NumBasisFunctions = 0;
	StartingOffset = 0;
	OrbitalType = TypeOfOrbital::unknownOrbitalType;
	BaseWavefunction = TypeOfWavefunction::unknownWavefunction;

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
		BaseWavefunction = TypeOfWavefunction::RHF;
		OrbitalType = TypeOfOrbital::OptimizedOrbital;
		switch (EnumValue(BaseWavefunction)) {
			case 2:
				BaseWavefunction = TypeOfWavefunction::UHF;
				break;
			case 3:
				BaseWavefunction = TypeOfWavefunction::ROHF;
				break;
			case 4:
				BaseWavefunction = TypeOfWavefunction::GVB;
				break;
			case 5:
				BaseWavefunction = TypeOfWavefunction::MCSCF;
				break;
			case 6:
				BaseWavefunction = TypeOfWavefunction::CI;
				break;
			case 7:
				BaseWavefunction = TypeOfWavefunction::RHFMP2;
				OrbitalType = TypeOfOrbital::NaturalOrbital;
				break;
			case 8:
				BaseWavefunction = TypeOfWavefunction::UHF;
				OrbitalType = TypeOfOrbital::NaturalOrbital;
				break;
			case 9:
				BaseWavefunction = TypeOfWavefunction::MCSCF;
				OrbitalType = TypeOfOrbital::NaturalOrbital;
				break;
			default:
				BaseWavefunction = TypeOfWavefunction::RHF;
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
				ResizeExact(SymType, nAlphaOrbs);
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
				ResizeExact(SymTypeB, nBetaOrbs);
			}
		}
		NumBetaOrbs = nBetaOrbs;
	}
}
const char * OrbitalRec::getOrbitalTypeText(void) const {
	switch (getOrbitalType()) {
		case TypeOfOrbital::OptimizedOrbital:
			if (getOrbitalWavefunctionType() == TypeOfWavefunction::MCSCF)
				return "MCSCF Optimized Orbitals";
			else
				return "Molecular EigenVectors";
			break;

		case TypeOfOrbital::NaturalOrbital:
			switch (getOrbitalWavefunctionType()) {
				case TypeOfWavefunction::UHF:
					return "UHF Natural Orbitals";
					break;
				case TypeOfWavefunction::GVB:
					return "Overlapping GVB Pair";
					break;
				case TypeOfWavefunction::MCSCF:
					return "MCSCF Natural Orbitals";
					break;
				case TypeOfWavefunction::CI:
					return "CI Natural Orbitals";
					break;
				case TypeOfWavefunction::RHFMP2:
					return "RMP2 Natural Orbitals";
					break;
				case TypeOfWavefunction::TDDFT:
					return "TD-DFT Natural Orbitals";
					break;
				case TypeOfWavefunction::EOM_CC:
					return "EOM-CC Natural Orbitals";
					break;
				default:
					return "Natural Orbitals";
			}
			break;

		case TypeOfOrbital::LocalizedOrbital:
			return "Localized Orbitals";
			break;
		case TypeOfOrbital::OrientedLocalizedOrbital:
			return "Oriented Localized Orbitals";
			break;
		case TypeOfOrbital::NonOrthogonalSVDLocalizedOrbital:
			return "Nonorthogonal SVD Localized Orbitals";
			break;
		case TypeOfOrbital::PPASVDLocalizedOrbital:
			return "PPA SVD Localized Orbitals";
			break;
		case TypeOfOrbital::SVDExternalLocalizedOrbital:
			return "SVD External Localized Orbitals";
			break;
		case TypeOfOrbital::SplitQAExternalLocalizedOrbital:
			return "SplitQA Localized Orbitals";
			break;
		case TypeOfOrbital::OrderedExternalLocalizedOrbital:
			return "Ordered External Localized Orbitals";
			break;
		case TypeOfOrbital::GuessOrbital:
			return "Initial Guess Orbitals";
			break;
		case TypeOfOrbital::DiabaticMolecularOrbital:
			return "CAS-SCF Diabatic Molecular Orbitals";
			break;
		case TypeOfOrbital::VB2000VBOrbital:
			return "VB2000 Valence Bond Orbitals";
		case TypeOfOrbital::VB2000InitialOrbital:
			return "VB2000 Initial Orbitals";
		case TypeOfOrbital::VB2000LocalizedMolecularOrbital:
			return "VB2000 Localized Molecular Orbitals";
		case TypeOfOrbital::VB2000MolecularOrbital:
			return "VB2000 Molecular Orbitals";
		case TypeOfOrbital::unknownOrbitalType: // a Molden file does not say what its orbitals are
			return "Molecular Orbitals";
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
		TypeOfOrbital OrbType = TypeOfOrbital::unknownOrbitalType;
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
			OrbType = TypeOfOrbital::VB2000VBOrbital;
		else if (-1 < FindKeyWord(Line, "VB2000 INITIAL ORBITALS", 22))
			OrbType = TypeOfOrbital::VB2000InitialOrbital;
		else if (-1 < FindKeyWord(Line, "VB2000 LMOS", 11))
			OrbType = TypeOfOrbital::VB2000LocalizedMolecularOrbital;
		else if (-1 < FindKeyWord(Line, "VB2000 MOS", 10))
			OrbType = TypeOfOrbital::VB2000MolecularOrbital;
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
		if ((Type != TypeOfWavefunction::RHF) && (iPass == 0)) {
			nAlpha = nOrbs;
		} else
			nBeta = nOrbs;
		if (Type == TypeOfWavefunction::UHF) {
			Target = &VectorsB;
			if (nOrbs < NumBasisFuncs) Buffer->BackupnLines(1);
		} else
			iPass++;
	}
// resize in case only the occupied orbs were present
	ReSize(nAlpha, nBeta);
	setOrbitalWavefunctionType(Type);
	if ((Type == TypeOfWavefunction::UHF) &&
		(-1 < FindKeyWord(Label.c_str(), "UHF NATURAL ORBITALS", 20))) {
		Buffer->SetFilePos(VecPos);
		ReadUHFVECOccupancies(*Buffer);
	}
	if (Type != TypeOfWavefunction::RHF) {
		Energy = {};
		SymType = {};
	}
	if (Type != TypeOfWavefunction::unknownWavefunction) {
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
		setOrbitalType(TypeOfOrbital::NaturalOrbital);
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
	/// The same for the monomial coefficients of a polynomial of degree l (no function weights).
	std::vector<double> RotatePolynomial(int l, const std::vector<double> & polynomial) const {
		const std::vector<double> & matrix = matrices[l - 2];
		const size_t n = polynomial.size();
		std::vector<double> result(n, 0.0);
		for (size_t m = 0; m < n; m++)
			for (size_t target = 0; target < n; target++)
				result[target] += polynomial[m] * matrix[m * n + target];
		return result;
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

/// A polynomial in x, y, z: the coefficient of each monomial, keyed by its powers.
/// Used to write down the spherical harmonic functions as they appear in the kernels.
struct Polynomial {
	std::map<std::array<int, 3>, double> terms;

	Polynomial() = default;
	Polynomial(double constant) { terms[{0, 0, 0}] = constant; }
	static Polynomial Monomial(int px, int py, int pz) {
		Polynomial result;
		result.terms[{px, py, pz}] = 1.0;
		return result;
	}
	friend Polynomial operator+(Polynomial a, const Polynomial & b) {
		for (const auto & t : b.terms) a.terms[t.first] += t.second;
		return a;
	}
	friend Polynomial operator-(const Polynomial & a, const Polynomial & b) {
		return a + Polynomial(-1.0) * b;
	}
	friend Polynomial operator*(const Polynomial & a, const Polynomial & b) {
		Polynomial result;
		for (const auto & s : a.terms)
			for (const auto & t : b.terms)
				result.terms[{s.first[0] + t.first[0], s.first[1] + t.first[1],
							  s.first[2] + t.first[2]}] += s.second * t.second;
		return result;
	}
};

/**
 * The 2l+1 functions of the spherical harmonic d to i shells, in the order and
 * with the relative normalization of CalculateMOAmplitude: a coefficient c
 * stands for the term c times the polynomial. (Factors common to a whole shell
 * do not matter to a rotation.)
 */
std::vector<Polynomial> SphericalFunctions(int l) {
	const Polynomial x = Polynomial::Monomial(1, 0, 0), y = Polynomial::Monomial(0, 1, 0),
					 z = Polynomial::Monomial(0, 0, 1);
	const Polynomial x2 = x * x, y2 = y * y, z2 = z * z, r2 = x2 + y2 + z2;
	const Polynomial x3 = x * x2, x4 = x2 * x2, x5 = x2 * x3, x6 = x3 * x3;
	const Polynomial y3 = y * y2, y4 = y2 * y2, y5 = y2 * y3, y6 = y3 * y3;
	const Polynomial z3 = z * z2, z4 = z2 * z2, z5 = z2 * z3, z6 = z3 * z3;
	const double s2 = std::sqrt(2.0), s3 = std::sqrt(3.0), s5 = std::sqrt(5.0), s7 = std::sqrt(7.0),
				 s8 = std::sqrt(8.0), s11 = std::sqrt(11.0);
	switch (l) {
		case 2:
			return {s3 * x * y, s3 * y * z, 0.5 * (3 * z2 - r2), s3 * x * z, s3 * 0.5 * (x2 - y2)};
		case 3:
			return {(s5 / s8) * (x3 - 3 * x * y2), (s5 * s3 * 0.5) * (x2 - y2) * z,
					(s3 / s8) * x * (5 * z2 - r2), 0.5 * z * (5 * z2 - 3 * r2),
					(s3 / s8) * y * (5 * z2 - r2), (s5 * s3) * x * y * z,
					(s5 / s8) * y * (3 * x2 - y2)};
		case 4:
			return {(s5 * s7 / 8.0) * (x4 + y4 - 6 * x2 * y2),
					(s5 * s7 / s8) * (x2 - 3 * y2) * x * z,
					(s5 / 4) * (x2 - y2) * (7 * z2 - r2),
					(s5 / s8) * x * z * (7 * z2 - 3 * r2),
					(1 / 8.0) * (35 * z4 - 30 * z2 * r2 + 3 * r2 * r2),
					(s5 / s8) * y * z * (7 * z2 - 3 * r2),
					(s5 / 2) * x * y * (7 * z2 - r2),
					(s5 * s7 / s8) * y * z * (3 * x2 - y2),
					(s5 * s7 / 2) * x * y * (x2 - y2)};
		case 5:
			return {(3 * s7 / (4 * s2)) * (x5 + 5 * x * y4 - 10 * x3 * y2),
					(s5 * s7 * 3 / 4) * (x4 - 6 * x2 * y2 + y4) * z,
					(s5 * s7 / (4 * s2)) * (x3 - 3 * x * y2) * (9 * z2 - r2),
					(s7 * s5 * s3 / 2) * (x2 - y2) * (3 * z3 - z * r2),
					(s5 * s3 / 4) * x * (21 * z4 - 14 * z2 * r2 + r2 * r2),
					0.25 * (63 * z5 - 70 * z3 * r2 + 15 * z * r2 * r2),
					(s5 * s3 / 4) * y * (21 * z4 - 14 * z2 * r2 + r2 * r2),
					(s7 * s5 * s3) * x * y * z * (3 * z2 - r2),
					(s5 * s7 / (4 * s2)) * (3 * x2 * y - y3) * (9 * z2 - r2),
					(s5 * s7 * 3) * (x2 * y - y3) * x * z,
					(3 * s7 / (4 * s2)) * (5 * x4 * y - 10 * x2 * y3 + y5)};
		case 6:
			return {(s11 * s7 * s3 / (4 * s2)) * (x6 - 15 * x4 * y2 + 15 * x2 * y4 - y6),
					(s7 * 3 * s11 / s8) * x * z * (x4 - 10 * x2 * y2 + 5 * y4),
					(s7 * 3 / 4) * (x4 - 6 * x2 * y2 + y4) * (11 * z2 - r2),
					(s7 * s5 * s3 / s8) * z * (11 * z2 - 3 * r2) * (x3 - 3 * x * y2),
					(s7 * s5 * s3 / std::sqrt(32.0)) * (x2 - y2) *
						(33 * z4 - 18 * z2 * r2 + r2 * r2),
					(s7 * s3 / 2) * x * z * (33 * z4 - 30 * z2 * r2 + 5 * r2 * r2),
					0.25 * (231 * z6 - 315 * z4 * r2 + 105 * z2 * r2 * r2 - 5 * r2 * r2 * r2),
					(s7 * s3 / 2) * y * z * (33 * z4 - 30 * z2 * r2 + 5 * r2 * r2),
					(s7 * s5 * s3 / s8) * x * y * (33 * z4 - 18 * z2 * r2 + r2 * r2),
					(s7 * s5 * s3 / s8) * z * (11 * z2 - 3 * r2) * (3 * x2 * y - y3),
					(s7 * 3) * x * y * (x2 - y2) * (11 * z2 - r2),
					(s7 * 3 * s11 / s8) * (y4 + 5 * x4 - 10 * x2 * y2) * y * z,
					(s11 * s7 * s3 / s8) * x * y * (3 * x4 - 10 * x2 * y2 + 3 * y4)};
	}
	return {};
}

/// The spherical functions of one l as monomial coefficients, and the way back.
struct SphericalShellBasis {
	size_t numFunctions;
	size_t numMonomials;
	/// numMonomials x numFunctions: column m is function m in the monomials of the Cartesian layout.
	std::vector<double> toMonomials;
	/// numFunctions x numMonomials: the least squares inverse of toMonomials, exact for
	/// polynomials in the span of the functions.
	std::vector<double> fromMonomials;
};

SphericalShellBasis MakeSphericalShellBasis(const CartesianShellLayout & layout) {
	const std::vector<Polynomial> functions = SphericalFunctions(layout.angularMomentum);
	SphericalShellBasis basis;
	const size_t m = basis.numFunctions = functions.size();
	const size_t n = basis.numMonomials = layout.functions.size();
	basis.toMonomials.assign(n * m, 0.0);
	for (size_t f = 0; f < m; f++)
		for (const auto & t : functions[f].terms)
			basis
				.toMonomials[static_cast<size_t>(layout.IndexOf(t.first[0], t.first[1])) * m + f] +=
				t.second;

	//Solve (A^T A) X = A^T by Gauss-Jordan elimination. The functions are independent, so
	//A^T A is positive definite and needs no pivoting.
	std::vector<double> normal(m * m, 0.0);
	std::vector<double> & inverse = basis.fromMonomials;
	inverse.assign(m * n, 0.0);
	for (size_t i = 0; i < m; i++) {
		for (size_t j = 0; j < m; j++)
			for (size_t k = 0; k < n; k++)
				normal[i * m + j] += basis.toMonomials[k * m + i] * basis.toMonomials[k * m + j];
		for (size_t k = 0; k < n; k++) inverse[i * n + k] = basis.toMonomials[k * m + i];
	}
	for (size_t col = 0; col < m; col++) {
		const double pivot = normal[col * m + col];
		for (size_t j = 0; j < m; j++) normal[col * m + j] /= pivot;
		for (size_t k = 0; k < n; k++) inverse[col * n + k] /= pivot;
		for (size_t row = 0; row < m; row++) {
			if (row == col) continue;
			const double factor = normal[row * m + col];
			for (size_t j = 0; j < m; j++) normal[row * m + j] -= factor * normal[col * m + j];
			for (size_t k = 0; k < n; k++) inverse[row * n + k] -= factor * inverse[col * n + k];
		}
	}
	return basis;
}

/// Rotates the coefficients (in place) of one spherical harmonic shell of angular
/// momentum l (2 to 6): expand in monomials, rotate those, project back. A rotation
/// keeps solid harmonics of degree l among themselves, so nothing is lost.
void RotateSphericalShell(const CartesianShellRotation & shells, int l, float * coefficients) {
	static const std::vector<SphericalShellBasis> bases = [] {
		std::vector<SphericalShellBasis> result;
		for (const CartesianShellLayout & layout : CartesianLayouts())
			result.push_back(MakeSphericalShellBasis(layout));
		return result;
	}();
	const SphericalShellBasis & basis = bases[static_cast<size_t>(l - 2)];
	const size_t m = basis.numFunctions, n = basis.numMonomials;
	std::vector<double> polynomial(n, 0.0);
	for (size_t k = 0; k < n; k++)
		for (size_t f = 0; f < m; f++)
			polynomial[k] += basis.toMonomials[k * m + f] * coefficients[f];
	const std::vector<double> rotated = shells.RotatePolynomial(l, polynomial);
	for (size_t f = 0; f < m; f++) {
		double sum = 0.0;
		for (size_t k = 0; k < n; k++) sum += basis.fromMonomials[f * n + k] * rotated[k];
		coefficients[f] = static_cast<float>(sum);
	}
}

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
				case SHSShell:
					ivec++;
				break;
				case LShell:	//The s part is unchanged, then the p part
				case SHLShell:
					ivec++;
					RotatePFunctions(rotation, &MOVector[ivec]);
					ivec += 3;
				break;
				case PShell:
				case SHPShell:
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
				case SHDShell:
					RotateSphericalShell(shells, 2, &MOVector[ivec]);
					ivec += 5;
					break;
				case SHFShell:
					RotateSphericalShell(shells, 3, &MOVector[ivec]);
					ivec += 7;
					break;
				case SHGShell:
					RotateSphericalShell(shells, 4, &MOVector[ivec]);
					ivec += 9;
					break;
				case SHHShell:
					RotateSphericalShell(shells, 5, &MOVector[ivec]);
					ivec += 11;
					break;
				case SHIShell:
					RotateSphericalShell(shells, 6, &MOVector[ivec]);
					ivec += 13;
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
