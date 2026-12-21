/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	MOAmplitude.cpp

	Orbital amplitude evaluation at a point (MO and AO), the shell and atom
	screening, and Frame::GetAODensity. Split out of orbitals.cpp.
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

namespace {

// These helpers sit in the loop over shells of the grid code: a call per shell costs more than the
// polynomial of a small shell, so they must be inlined.
#if defined(_MSC_VER)
#define MMP_FORCE_INLINE __forceinline
#else
#define MMP_FORCE_INLINE inline __attribute__((always_inline))
#endif

/// The powers of the displacement from an atom to a point that the angular parts of the shells are built from.
struct PointPowers {
	float x, y, z, x2, y2, z2, r2;
};

/// Displacement (Bohr) from the atom to the point and its squares.
MMP_FORCE_INLINE PointPowers MakePointPowers(float X_value, float Y_value, float Z_value, const mpAtom & atom) {
	PointPowers p;
	p.x = X_value - atom.Position.x*kAng2BohrConversion;
	p.y = Y_value - atom.Position.y*kAng2BohrConversion;
	p.z = Z_value - atom.Position.z*kAng2BohrConversion;
	p.x2 = p.x*p.x;
	p.y2 = p.y*p.y;
	p.z2 = p.z*p.z;
	p.r2 = p.x2+p.y2+p.z2;
	return p;
}

/// Number of basis functions of a shell. UseSphericalHarmonics shells are the shell type plus 10.
/// An unknown type has none (and is skipped by every caller).
constexpr int ShellFunctionCount(int type) {
	switch (type) {
		case LShell:
		case SHLShell:
			return 4;
		case SShell:
		case SHSShell:
			return 1;
		case PShell:
		case SHPShell:
			return 3;
		case DShell:
			return 6;
		case FShell:
			return 10;
		case GShell:
			return 15;
		case HShell:
			return 21;
		case IShell:
			return 28;
		case SHDShell:
			return 5;
		case SHFShell:
			return 7;
		case SHGShell:
			return 9;
		case SHHShell:
			return 11;
		case SHIShell:
			return 13;
	}
	return 0;
}

// Angular part of one shell at a point: sum over the shell's functions of
// (normalization * x^a y^b z^c) * MO coefficient. v points at the shell's first coefficient.
// The expressions are the original ones; the summation order and the float/double mixing must not change.
MMP_FORCE_INLINE float ShellAngularP(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	float VectorSum;
	VectorSum = x*v[0];
	VectorSum += y*v[1];
	VectorSum += z*v[2];
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularD(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float sqrt3 = sqrt(3.0);
	float VectorSum, tempSum;
	VectorSum = x2*v[0];
	VectorSum += y2*v[1];
	VectorSum += z2*v[2];
	// unrolled sqrt3(xy vec[+3] + xz vec[+4] + yz vec[+5])
	tempSum = x*y*v[3];
	tempSum += x*z*v[4];
	tempSum += y*z*v[5];
	tempSum *= sqrt3;
	VectorSum += tempSum;
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularF(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	float VectorSum;
	VectorSum = x*x2*v[0]+y*y2*v[1]+
				z*z2*v[2]+sqrt5*(x2*y*v[3]+
				x2*z*v[4]+x*y2*v[5]+
				y2*z*v[6]+x*z2*v[7]+
				y*z2*v[8]+sqrt3*x*y*z*v[9]);
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularG(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float sqrt3 = sqrt(3.0);
	const float onedsqrt3 = 1/sqrt3;
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	float VectorSum;
	VectorSum = x2*x2*v[0]+y2*y2*v[1]+
				z2*z2*v[2]+sqrt7*
				(x*x2*y*v[3]+x*x2*z*v[4]+
				x*y*y2*v[5]+y*y2*z*v[6]+
				x*z*z2*v[7]+y*z*z2*v[8]+
				sqrt5*(onedsqrt3*(x2*y2*v[9]+
				x2*z2*v[10]+y2*z2*v[11])+
				x2*y*z*v[12]+x*y2*z*v[13]+
				x*y*z2*v[14]));
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularH(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float sqrt3 = sqrt(3.0);
	const float onedsqrt3 = 1/sqrt3;
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	float VectorSum;
	VectorSum = x*x2*x2*v[0]+y*y2*y2*v[1]+
				z*z2*z2*v[2]+
				sqrt9*(x2*x2*y*v[3]+x2*x2*z*v[4]+
				 x*y2*y2*v[5]+y2*y2*z*v[6]+
				 x*z2*z2*v[7]+y*z2*z2*v[8]+
				 sqrt7*(onedsqrt3*(x*x2*y2*v[9]+
						x*x2*z2*v[10]+x2*y2*y*v[11]+
						y2*y*z2*v[12]+x2*z*z2*v[13]+
						y2*z*z2*v[14])+
						x*x2*y*z*v[15]+x*y*y2*z*v[16]+
						x*y*z*z2*v[17]+
				sqrt5*onedsqrt3*(x2*y2*z*v[18]+x2*y*z2*v[19]+
								 x*y2*z2*v[20])));
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularI(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	const float sqrt11 = sqrt(11.0);
	float VectorSum;
	VectorSum = x2*x2*x2*v[0]+y2*y2*y2*v[1]+
				z2*z2*z2*v[2]+
				sqrt11*(x*x2*x2*y*v[3]+x*x2*x2*z*v[4]+
						x*y*y2*y2*v[5]+y*y2*y2*z*v[6]+
						x*z*z2*z2*v[7]+y*z*z2*z2*v[8]+
					sqrt3*(x2*x2*y2*v[9]+x2*x2*z2*v[10]+
						x2*y2*y2*v[11]+y2*y2*z2*v[12]+
						x2*z2*z2*v[13]+y2*z2*z2*v[14])+
					sqrt9*(x2*x2*y*z*v[15]+x*y2*y2*z*v[16]+
						x*y*z2*z2*v[17])+
					(sqrt3*sqrt7/sqrt5)*(x*x2*y*y2*v[18]+
						x*x2*z*z2*v[19]+y*y2*z*z2*v[20])+
					sqrt3*sqrt7*(x*x2*y2*z*v[21]+x*x2*y*z2*v[22]+
						x2*y*y2*z*v[23]+x*y*y2*z2*v[24]+
						x2*y*z*z2*v[25]+x*y2*z*z2*v[26])+
					sqrt5*sqrt7*x2*y2*z2*v[27]);
	return VectorSum;
}

// Normalized except for the common 1/sqrt(4pi).
MMP_FORCE_INLINE float ShellAngularSphericalD(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float r2 = p.r2;
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	float VectorSum;
	VectorSum = sqrt5*(sqrt3*(x*y*v[0]+y*z*v[1])+
				0.5*(3*z2-r2)*v[2]+
				sqrt3*(x*z*v[3]+0.5*(x2-y2)*v[4]));
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularSphericalF(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float r2 = p.r2;
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	float VectorSum;
	VectorSum = sqrt7*((sqrt5/sqrt(8.0))*(x*x2-3*x*y2)*v[0]+
				(sqrt5*sqrt3*0.5)*(x2-y2)*z*v[1]+
				(sqrt3/sqrt(8.0))*x*(5*z2-r2)*v[2]+
				0.5*z*(5*z2-3*r2)*v[3]+
				(sqrt3/sqrt(8.0))*y*(5*z2-r2)*v[4]+
				(sqrt5*sqrt3)*x*y*z*v[5]+
				(sqrt5/sqrt(8.0))*y*(3*x2-y2)*v[6]);
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularSphericalG(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float r2 = p.r2;
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	float VectorSum;
	VectorSum = 3*((sqrt5*sqrt7/8.0)*(x2*x2+y2*y2-6*x2*y2)*v[0]+
				(sqrt5*sqrt7/sqrt(8.0))*(x2-3*y2)*x*z*v[1]+
				(sqrt5/4)*(x2-y2)*(7*z2-r2)*v[2]+
				(sqrt5/sqrt(8.0))*x*z*(7*z2-3*r2)*v[3]+
				((35*z2*z2-30*z2*r2+3*r2*r2)/8.0)*v[4]+
				(sqrt5/sqrt(8.0))*y*z*(7*z2-3*r2)*v[5]+
				(sqrt5/2)*x*y*(7*z2-r2)*v[6]+
				(sqrt5*sqrt7/sqrt(8.0))*y*z*(3*x2-y2)*v[7]+
				(sqrt5*sqrt7/2)*x*y*(x2-y2)*v[8]);
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularSphericalH(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float r2 = p.r2;
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	const float sqrt11 = sqrt(11.0);
	float VectorSum;
	float x3 = x*x2;
	float x4 = x2*x2;
	float x5 = x2*x3;
	float y3 = y*y2;
	float y4 = y2*y2;
	float y5 = y2*y3;
	float z3 = z*z2;
	float z4 = z2*z2;
	float z5 = z2*z3;
	VectorSum = sqrt11*0.5*((sqrt9*sqrt7/(4.0*sqrt(2.0)))*(x5+5.0*x*y4-10.0*x3*y2)*v[0]+
				(sqrt5*sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*z*v[1]+
				(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(x3-3.0*x*y2)*(9*z2-r2)*v[2]+
				(sqrt7*sqrt5*sqrt3/2.0)*(x2-y2)*(3*z3-z*r2)*v[3]+
				(sqrt5*sqrt3/4.0)*x*(21*z4-14.0*z2*r2+r2*r2)*v[4]+
				((63*z5-70*z3*r2+15*z*r2*r2)/4.0)*v[5]+
				(sqrt5*sqrt3/4.0)*y*(21*z4-14.0*z2*r2+r2*r2)*v[6]+
				(sqrt7*sqrt5*sqrt3)*x*y*z*(3*z2-r2)*v[7]+
				(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(3.0*x2*y-y3)*(9*z2-r2)*v[8]+
				(sqrt5*sqrt7*sqrt9/4.0)*(x2*y-y3)*x*z*v[9]+
				(sqrt9*sqrt7/(4.0*sqrt(2.0)))*(5*x4*y-10.0*x2*y3+y5)*v[10]);
	return VectorSum;
}

MMP_FORCE_INLINE float ShellAngularSphericalI(const PointPowers & p, const float * const v) {
	const float x = p.x;
	const float y = p.y;
	const float z = p.z;
	const float x2 = p.x2;
	const float y2 = p.y2;
	const float z2 = p.z2;
	const float r2 = p.r2;
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	const float sqrt11 = sqrt(11.0);
	const float sqrt13 = sqrt(13.0);
	float VectorSum;
	float x3 = x*x2;
	float x4 = x2*x2;
	float x6 = x3*x3;
	float y3 = y*y2;
	float y4 = y2*y2;
	float y6 = y3*y3;
	float z3 = z*z2;
	float z4 = z2*z2;
	float z6 = z3*z3;
	VectorSum = sqrt13*0.25*((sqrt11*sqrt7*sqrt3/(4.0*sqrt(2.0)))*(x6-15.0*x4*y2+15*x2*y4-y6)*v[0]+
				(sqrt7*sqrt9*sqrt11/sqrt(8.0))*x*z*(x4-10.0*x2*y2+5.0*y4)*z*v[1]+
				(sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*(11*z2-r2)*v[2]+
				(sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(x3-3.0*x*y2)*v[3]+
				(sqrt7*sqrt5*sqrt3/sqrt(32.0))*(x2-y2)*(33*z4-18.0*z2*r2+r2*r2)*v[4]+
				(sqrt7*sqrt3/2.0)*x*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*v[5]+
				((231*z6-315*z4*r2+105*z2*r2*r2-5.0*r2*r2*r2)/4.0)*v[6]+
				(sqrt7*sqrt3/2.0)*y*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*v[7]+
				(sqrt7*sqrt5*sqrt3/sqrt(8.0))*x*y*(33*z4-18.0*z2*r2+r2*r2)*v[8]+
				(sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(3*x2*y-y3)*v[9]+
				(sqrt7*sqrt9)*x*y*(x2-y2)*(11*z2-r2)*v[10]+
				(sqrt7*sqrt9*sqrt11/sqrt(8.0))*(y4+5*x4-10*x2*y2)*y*z*v[11]+
				(sqrt11*sqrt7*sqrt3/sqrt(8.0))*x*y*(3*x4-10.0*x2*y2+3*y4)*v[12]);
	return VectorSum;
}

/// Adds the p part of an L shell, which has its own contraction coefficients (NormCoef[NumPrims..]).
MMP_FORCE_INLINE void AddLShellPPart(const BasisShell & shell, const PointPowers & p, const float * const v, float & Amplitude) {
	float VectorSum = p.x*v[1]+p.y*v[2]+p.z*v[3];
	if (fabs(VectorSum) > 1.0e-6) {
		long NumPrims = shell.NumPrims;
		float expcr2 = 0.0;
		for (long iprim=0; iprim<NumPrims; iprim++) {
			expcr2 += shell.NormCoef[iprim+NumPrims]*
					exp(-p.r2*shell.Exponent[iprim]);
		}
		Amplitude += expcr2*VectorSum;
	}
}

/// Sets VectorSum to the angular part of a shell of the given type and returns the number of its
/// functions (0 for an unknown type, which leaves VectorSum unchanged). The p part of an L shell, which
/// has its own contraction, is added to Amplitude by AddLPart before its s part is taken as VectorSum.
template <void (*AddLPart)(const BasisShell &, const PointPowers &, const float *, float &)>
MMP_FORCE_INLINE int ShellAngularPart(const BasisShell & shell, int type, const PointPowers & p, const float * const v,
		float & VectorSum, float & Amplitude) {
	switch (type) {
		case LShell:
		case SHLShell:
			AddLPart(shell, p, v, Amplitude);
			VectorSum = v[0];
			return ShellFunctionCount(LShell);
		case SShell:
		case SHSShell:
			VectorSum = v[0];
			return ShellFunctionCount(SShell);
		case PShell:
		case SHPShell:
			VectorSum = ShellAngularP(p, v);
			return ShellFunctionCount(PShell);
		case DShell:
			VectorSum = ShellAngularD(p, v);
			return ShellFunctionCount(DShell);
		case FShell:
			VectorSum = ShellAngularF(p, v);
			return ShellFunctionCount(FShell);
		case GShell:
			VectorSum = ShellAngularG(p, v);
			return ShellFunctionCount(GShell);
		case HShell:
			VectorSum = ShellAngularH(p, v);
			return ShellFunctionCount(HShell);
		case IShell:
			VectorSum = ShellAngularI(p, v);
			return ShellFunctionCount(IShell);
		case SHDShell:
			VectorSum = ShellAngularSphericalD(p, v);
			return ShellFunctionCount(SHDShell);
		case SHFShell:
			VectorSum = ShellAngularSphericalF(p, v);
			return ShellFunctionCount(SHFShell);
		case SHGShell:
			VectorSum = ShellAngularSphericalG(p, v);
			return ShellFunctionCount(SHGShell);
		case SHHShell:
			VectorSum = ShellAngularSphericalH(p, v);
			return ShellFunctionCount(SHHShell);
		case SHIShell:
			VectorSum = ShellAngularSphericalI(p, v);
			return ShellFunctionCount(SHIShell);
	}
	return 0;
}

/// Adds the contribution of a shell whose angular part is VectorSum, if it is large enough to matter.
MMP_FORCE_INLINE void AddShellAmplitude(const BasisShell & shell, float r2, float VectorSum, float & Amplitude) {
	if (fabs(VectorSum) > 1.0e-6) {
		float expcr2 = 0.0;
			//Form contracted exponential
		for (long iprim=0; iprim<shell.NumPrims; iprim++) {
			expcr2 += shell.NormCoef[iprim]*
					exp(-r2*shell.Exponent[iprim]);
		}
		Amplitude += expcr2*VectorSum;
	}
}

/// Same as AddLShellPPart with the single precision exponential and the exponent cutoff of CalculateMOAmplitude2.
MMP_FORCE_INLINE void AddLShellPPart2(const BasisShell & shell, const PointPowers & p, const float * const v, float & Amplitude) {
	float VectorSum = p.x*v[1]+p.y*v[2]+p.z*v[3];
	if (fabs(VectorSum) > kShellScreenThreshold) {
		long NumPrims = shell.NumPrims;
		float expcr2 = 0.0;
		for (long iprim=0; iprim<NumPrims; iprim++) {
			float exptemp = -p.r2*shell.Exponent[iprim];
			if (exptemp > kExpCutoff) {
				expcr2 += shell.NormCoef[iprim+NumPrims]*
				expf(exptemp);
			}
		}
		Amplitude += expcr2*VectorSum;
	}
}

/// Same as AddShellAmplitude with the single precision exponential and the exponent cutoff of CalculateMOAmplitude2.
MMP_FORCE_INLINE void AddShellAmplitude2(const BasisShell & shell, float r2, float VectorSum, float & Amplitude) {
	if (fabs(VectorSum) > kShellScreenThreshold) {
		float expcr2 = 0.0;
		//Form contracted exponential
		for (long iprim=0; iprim<shell.NumPrims; iprim++) {
			float exptemp = -r2*shell.Exponent[iprim];
			if (exptemp > kExpCutoff) {
				expcr2 += shell.NormCoef[iprim]*
				expf(exptemp);
			}
		}
		Amplitude += expcr2*VectorSum;
	}
}

// Coefficients of one shell as they are stored for the grid loops: the MO coefficient times the
// normalization constants of the shell's functions. v points at the shell's first coefficient.

inline void AppendReducedL(const float * const v, std::vector<float> & out) {
	//The p part of the L shell must be handled seperately since it has two
	//normalization factors for the same shell
	out.push_back(v[0]);
	out.push_back(v[1]);
	out.push_back(v[2]);
	out.push_back(v[3]);
}

inline void AppendReducedS(const float * const v, std::vector<float> & out) {
	out.push_back(v[0]);
}

inline void AppendReducedP(const float * const v, std::vector<float> & out) {
	out.push_back(v[0]);
	out.push_back(v[1]);
	out.push_back(v[2]);
}

inline void AppendReducedD(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	out.push_back(v[0]);
	out.push_back(v[1]);
	out.push_back(v[2]);
	out.push_back(sqrt3*v[3]);
	out.push_back(sqrt3*v[4]);
	out.push_back(sqrt3*v[5]);
}

inline void AppendReducedF(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	out.push_back(v[0]);
	out.push_back(v[1]);
	out.push_back(v[2]);
	out.push_back(sqrt5*v[3]);
	out.push_back(sqrt5*v[4]);
	out.push_back(sqrt5*v[5]);
	out.push_back(sqrt5*v[6]);
	out.push_back(sqrt5*v[7]);
	out.push_back(sqrt5*v[8]);
	out.push_back(sqrt5*sqrt3*v[9]);
}

inline void AppendReducedG(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float onedsqrt3 = 1/sqrt3;
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	out.push_back(v[0]);
	out.push_back(v[1]);
	out.push_back(v[2]);
	out.push_back(sqrt7*v[3]);
	out.push_back(sqrt7*v[4]);
	out.push_back(sqrt7*v[5]);
	out.push_back(sqrt7*v[6]);
	out.push_back(sqrt7*v[7]);
	out.push_back(sqrt7*v[8]);
	out.push_back(sqrt7*sqrt5*onedsqrt3*v[9]);
	out.push_back(sqrt7*sqrt5*onedsqrt3*v[10]);
	out.push_back(sqrt7*sqrt5*onedsqrt3*v[11]);
	out.push_back(sqrt7*sqrt5*v[12]);
	out.push_back(sqrt7*sqrt5*v[13]);
	out.push_back(sqrt7*sqrt5*v[14]);
}

inline void AppendReducedH(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float onedsqrt3 = 1/sqrt3;
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	out.push_back(v[0]);
	out.push_back(v[1]);
	out.push_back(v[2]);
	out.push_back(sqrt9*v[3]);
	out.push_back(sqrt9*v[4]);
	out.push_back(sqrt9*v[5]);
	out.push_back(sqrt9*v[6]);
	out.push_back(sqrt9*v[7]);
	out.push_back(sqrt9*v[8]);
	out.push_back(sqrt9*sqrt7*onedsqrt3*v[9]);
	out.push_back(sqrt9*sqrt7*onedsqrt3*v[10]);
	out.push_back(sqrt9*sqrt7*onedsqrt3*v[11]);
	out.push_back(sqrt9*sqrt7*onedsqrt3*v[12]);
	out.push_back(sqrt9*sqrt7*onedsqrt3*v[13]);
	out.push_back(sqrt9*sqrt7*onedsqrt3*v[14]);
	out.push_back(sqrt9*sqrt7*v[15]);
	out.push_back(sqrt9*sqrt7*v[16]);
	out.push_back(sqrt9*sqrt7*v[17]);
	out.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*v[18]);
	out.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*v[19]);
	out.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*v[20]);
}

inline void AppendReducedI(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	const float sqrt11 = sqrt(11.0);
	out.push_back(v[0]);
	out.push_back(v[1]);
	out.push_back(v[2]);
	out.push_back(sqrt11*v[3]);
	out.push_back(sqrt11*v[4]);
	out.push_back(sqrt11*v[5]);
	out.push_back(sqrt11*v[6]);
	out.push_back(sqrt11*v[7]);
	out.push_back(sqrt11*v[8]);
	out.push_back(sqrt11*sqrt3*v[9]);
	out.push_back(sqrt11*sqrt3*v[10]);
	out.push_back(sqrt11*sqrt3*v[11]);
	out.push_back(sqrt11*sqrt3*v[12]);
	out.push_back(sqrt11*sqrt3*v[13]);
	out.push_back(sqrt11*sqrt3*v[14]);
	out.push_back(sqrt11*sqrt9*v[15]);
	out.push_back(sqrt11*sqrt9*v[16]);
	out.push_back(sqrt11*sqrt9*v[17]);
	out.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*v[18]);
	out.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*v[19]);
	out.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*v[20]);
	out.push_back(sqrt11*sqrt3*sqrt7*v[21]);
	out.push_back(sqrt11*sqrt3*sqrt7*v[22]);
	out.push_back(sqrt11*sqrt3*sqrt7*v[23]);
	out.push_back(sqrt11*sqrt3*sqrt7*v[24]);
	out.push_back(sqrt11*sqrt3*sqrt7*v[25]);
	out.push_back(sqrt11*sqrt3*sqrt7*v[26]);
	out.push_back(sqrt11*sqrt5*sqrt7*v[27]);
}

inline void AppendReducedSphericalD(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	out.push_back(sqrt5*sqrt3*v[0]);
	out.push_back(sqrt5*sqrt3*v[1]);
	out.push_back(sqrt5*0.5f*v[2]);
	out.push_back(sqrt5*sqrt3*v[3]);
	out.push_back(sqrt5*sqrt3*0.5f*v[4]);
}

inline void AppendReducedSphericalF(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	out.push_back(sqrt7*(sqrt5/sqrt(8.0))*v[0]);
	out.push_back(sqrt7*(sqrt5*sqrt3*0.5f)*v[1]);
	out.push_back(sqrt7*(sqrt3/sqrt(8.0))*v[2]);
	out.push_back(sqrt7*0.5*v[3]);
	out.push_back(sqrt7*(sqrt3/sqrt(8.0))*v[4]);
	out.push_back(sqrt7*(sqrt5*sqrt3)*v[5]);
	out.push_back(sqrt7*(sqrt5/sqrt(8.0))*v[6]);
}

inline void AppendReducedSphericalG(const float * const v, std::vector<float> & out) {
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	out.push_back(3*(sqrt5*sqrt7/8.0)*v[0]);
	out.push_back(3*(sqrt5*sqrt7/sqrt(8.0))*v[1]);
	out.push_back(3*(sqrt5/4.0)*v[2]);
	out.push_back(3*(sqrt5/sqrt(8.0))*v[3]);
	out.push_back(3.0/8.0*v[4]);
	out.push_back(3*(sqrt5/sqrt(8.0))*v[5]);
	out.push_back(3*(sqrt5/2.0)*v[6]);
	out.push_back(3*(sqrt5*sqrt7/sqrt(8.0))*v[7]);
	out.push_back(3*(sqrt5*sqrt7/2.0)*v[8]);
}

inline void AppendReducedSphericalH(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	const float sqrt11 = sqrt(11.0);
	out.push_back(sqrt11*0.5*(sqrt9*sqrt7/(4.0*sqrt(2.0)))*v[0]);
	out.push_back(sqrt11*0.5*(sqrt5*sqrt7*sqrt9/4.0)*v[1]);
	out.push_back(sqrt11*0.5*(sqrt5*sqrt7/(4.0*sqrt(2.0)))*v[2]);
	out.push_back(sqrt11*0.5*(sqrt7*sqrt5*sqrt3/2.0)*v[3]);
	out.push_back(sqrt11*0.5*(sqrt5*sqrt3/4.0)*v[4]);
	out.push_back(sqrt11*0.5*0.25*v[5]);
	out.push_back(sqrt11*0.5*(sqrt5*sqrt3/4.0)*v[6]);
	out.push_back(sqrt11*0.5*(sqrt7*sqrt5*sqrt3)*v[7]);
	out.push_back(sqrt11*0.5*(sqrt5*sqrt7/(4.0*sqrt(2.0)))*v[8]);
	out.push_back(sqrt11*0.5*(sqrt5*sqrt7*sqrt9/4.0)*v[9]);
	out.push_back(sqrt11*0.5*(sqrt9*sqrt7/(4.0*sqrt(2.0)))*v[10]);
}

inline void AppendReducedSphericalI(const float * const v, std::vector<float> & out) {
	const float sqrt3 = sqrt(3.0);
	const float sqrt5 = sqrt(5.0);
	const float sqrt7 = sqrt(7.0);
	const float sqrt9 = 3.0;
	const float sqrt11 = sqrt(11.0);
	const float sqrt13 = sqrt(13.0);
	out.push_back(sqrt13*0.25*(sqrt11*sqrt7*sqrt3/(4.0*sqrt(2.0)))*v[0]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt9*sqrt11/sqrt(8.0))*v[1]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt9/4.0)*v[2]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(8.0))*v[3]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(32.0))*v[4]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt3/2.0)*v[5]);
	out.push_back(sqrt13*0.25*0.25*v[6]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt3/2.0)*v[7]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(8.0))*v[8]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(8.0))*v[9]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt9)*v[10]);
	out.push_back(sqrt13*0.25*(sqrt7*sqrt9*sqrt11/sqrt(8.0))*v[11]);
	out.push_back(sqrt13*0.25*(sqrt11*sqrt7*sqrt3/sqrt(8.0))*v[12]);
}

/// Appends the reduced coefficients of a shell of the given type; an unknown type appends nothing.
inline void AppendReducedCoefficients(int type, const float * const v, std::vector<float> & out) {
	switch (type) {
		case LShell:
		case SHLShell:
			AppendReducedL(v, out);
			break;
		case SShell:
		case SHSShell:
			AppendReducedS(v, out);
			break;
		case PShell:
		case SHPShell:
			AppendReducedP(v, out);
			break;
		case DShell:
			AppendReducedD(v, out);
			break;
		case FShell:
			AppendReducedF(v, out);
			break;
		case GShell:
			AppendReducedG(v, out);
			break;
		case HShell:
			AppendReducedH(v, out);
			break;
		case IShell:
			AppendReducedI(v, out);
			break;
		case SHDShell:
			AppendReducedSphericalD(v, out);
			break;
		case SHFShell:
			AppendReducedSphericalF(v, out);
			break;
		case SHGShell:
			AppendReducedSphericalG(v, out);
			break;
		case SHHShell:
			AppendReducedSphericalH(v, out);
			break;
		case SHIShell:
			AppendReducedSphericalI(v, out);
			break;
	}
}

} // namespace

/** Setup a filtered arrays that remove unneeded atoms and shells and combine the coefficients with
 the normalization constants to simplify the computation of the distance specific part.
 */
void SetupMOScreens(const BasisSet * const Basis, const float * const MOVector, const mpAtom * const Atoms, std::vector<int> & AtomScreen,
					std::vector<int> & ShellScreen, long NumAtoms, std::vector<CPoint3D> & reducedAtomPos,
					std::vector<short> & shellsPerAtom, std::vector<float> & reducedVector, std::vector<int> & shellTypes, std::vector<int> &shellIndex, bool UseSphericalHarmonics) {
	long ivec = 0, nshell=0;
	long shellCounter=0, atomCounter=0;
	long atomCount = NumAtoms;
	if (atomCount > (Basis->BasisMap.size()/2)) atomCount = Basis->BasisMap.size()/2;
	float VectorSum;
	const std::vector<BasisShell> & Shells=Basis->Shells;
	AtomScreen.reserve(NumAtoms);
	for (long iatom=0; iatom<atomCount; iatom++) {
		bool computeAtom = false;
		int atomSkip=0;
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
			int	type = Shells[ishell].ShellType;
			if (UseSphericalHarmonics) type += 10;
			const int numFunctions = ShellFunctionCount(type);
			VectorSum = 0.0;
			for (int ifunc=0; ifunc<numFunctions; ifunc++) {
				VectorSum += fabs(MOVector[ivec]);
				ivec++;
			}
			ShellScreen.push_back((fabs(VectorSum) > kShellScreenThreshold) ? 0 : numFunctions);
			if (ShellScreen[nshell]) shellCounter++;
			computeAtom = computeAtom || (ShellScreen[nshell] == 0);
			if (!computeAtom) atomSkip += numFunctions;
			nshell++;
		}
		if (computeAtom)
			AtomScreen.push_back(0);
		else
			AtomScreen.push_back(atomSkip);
		if (!computeAtom) atomCounter++;
	}
//	wxString foo;
//	foo << wxT(" Screens: saved ") << shellCounter << wxT(" out of ")  << nshell << wxT(" shells") <<
//	wxT(" and ") << atomCounter << wxT(" out of ") << NumAtoms << wxT(" atoms");
//	wxLogMessage(foo);
	//Use the screening arrays to create reduced vectors of atoms/MOVector
	//this may seem redundant but doing it once here pulls some logic out of the loop over grid points so saves a lot later.
	nshell = 0;
	ivec = 0;
	for (int iatom=0; iatom<atomCount; iatom++) {
		int shellpatom=0;
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
			//Now multiply by the appropriate x, y, z factors
			int	type = Shells[ishell].ShellType;
			if (UseSphericalHarmonics) type += 10;
			const bool keepShell = (ShellScreen[nshell])==0;
			if (keepShell) {
				shellTypes.push_back(type);
				shellIndex.push_back((int)ishell);
				shellpatom++;
			}
			//The spherical harmonic d to i shells add their coefficients even for a shell that is screened out
			//(the other shell types add only the shells that are kept).
			if (keepShell || type >= SHDShell)
				AppendReducedCoefficients(type, MOVector+ivec, reducedVector);
			ivec += ShellFunctionCount(type);
			nshell++;
		}
		if ((AtomScreen[iatom])==0) {
			reducedAtomPos.push_back(Atoms[iatom].Position);
			shellsPerAtom.push_back(shellpatom);
		}
	}
}
//Computes the MO Amplitude at the specified x,y,z
float CalculateMOAmplitude(float X_value, float Y_value, float Z_value, const mpAtom * const Atoms,
		const BasisSet * const Basis, const float * const MOVector, long NumAtoms, bool UseSphericalHarmonics) {
	long ivec = 0;
	float VectorSum = 0.0, Amplitude=0.0;
	const std::vector<BasisShell> & Shells=Basis->Shells;

					//loop over the atoms/shells
	for (long iatom=0; iatom<NumAtoms; iatom++) {
		if (iatom >= Basis->MapLength) continue;
		const PointPowers pt = MakePointPowers(X_value, Y_value, Z_value, Atoms[iatom]);
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
				//Now multiply by the appropriate x, y, z factors
			int	type = Shells[ishell].ShellType;
			if (UseSphericalHarmonics) type += 10;
				//The p part of the L shell is handled seperately since it has two
				//normalization factors for the same shell
			ivec += ShellAngularPart<AddLShellPPart>(Shells[ishell], type, pt, MOVector+ivec, VectorSum, Amplitude);
				//Only calculate the exponential if the vector is large enough
			AddShellAmplitude(Shells[ishell], pt.r2, VectorSum, Amplitude);
		}
	}
	return Amplitude;
}
//Computes the MO Amplitude at the specified x,y,z
float CalculateMOAmplitude2(float X_value, float Y_value, float Z_value, const mpAtom * const Atoms,
						   const BasisSet * const Basis, const float * const MOVector, long NumAtoms, 
							const std::vector<int> * atomScreen, const std::vector<int> * shellScreen, bool UseSphericalHarmonics) {
	
	//This shows some promisebut the results are not correct as skipped shells are not skipped in the MOVector properly
	long ivec = 0;
	float VectorSum = 0.0, Amplitude=0.0;
	const std::vector<BasisShell> & Shells=Basis->Shells;
	
	int nShell=0;
	//loop over the atoms/shells
	for (long iatom=0; iatom<NumAtoms; iatom++) {
		if (iatom >= Basis->MapLength) continue;	// no basis functions (EFP, MM atoms)
		if ((*atomScreen)[iatom]) {
			nShell += Basis->BasisMap[2*iatom+1] - Basis->BasisMap[2*iatom];
			ivec+=(*atomScreen)[iatom];
			continue;
		}
		const PointPowers pt = MakePointPowers(X_value, Y_value, Z_value, Atoms[iatom]);
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
			nShell++;
			if ((*shellScreen)[nShell-1]) {
				ivec += (*shellScreen)[nShell-1];
				continue;
			}
			//Now multiply by the appropriate x, y, z factors
			int	type = Shells[ishell].ShellType;
			if (UseSphericalHarmonics) type += 10;
			//The p part of the L shell must be handled seperately since it has two
			//normalization factors for the same shell
			ivec += ShellAngularPart<AddLShellPPart2>(Shells[ishell], type, pt, MOVector+ivec, VectorSum, Amplitude);
			//Only calculate the exponential if the vector is large enough
			AddShellAmplitude2(Shells[ishell], pt.r2, VectorSum, Amplitude);
		}
	}
	return Amplitude;
}
//Computes the AO Amplitude vector at the specified x,y,z
void CalculateAOAmplitudeVector(float X_value, float Y_value, float Z_value, mpAtom *Atoms,
		BasisSet *Basis, float *AOVector, long NumAtoms) {
	long ivec = 0, NumPrims;
	float	x, y, z, x2, y2, z2, r2, expcr2;
	std::vector<BasisShell> & Shells=Basis->Shells;

		//Set up normalization constants for d,f,g functions
	float sqrt3 = sqrt(3.0);
	float onedsqrt3 = 1/sqrt3;
	float sqrt5 = sqrt(5.0);
	float sqrt7 = sqrt(7.0);
	float sqrt9 = 3.0;
	float sqrt11 = sqrt(11.0);
					//loop over the atoms/shells
	for (long iatom=0; iatom<NumAtoms; iatom++) {
		if (iatom >= Basis->MapLength) continue;
		x = X_value - Atoms[iatom].Position.x*kAng2BohrConversion;
		y = Y_value - Atoms[iatom].Position.y*kAng2BohrConversion;
		z = Z_value - Atoms[iatom].Position.z*kAng2BohrConversion;
		x2 = x*x;
		y2 = y*y;
		z2 = z*z;
		r2 = x2+y2+z2;
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
			expcr2 = 0.0;
				//Form contracted exponential
			for (long iprim=0; iprim<Shells[ishell].NumPrims; iprim++) {
				expcr2 += Shells[ishell].NormCoef[iprim]*
						exp(-r2*Shells[ishell].Exponent[iprim]);
			}
				//Now multiply by the appropriate x, y, z factors
			switch (Shells[ishell].ShellType) {
				case LShell:
					AOVector[ivec] = expcr2;
						//The p part of the L shell must be handled seperately since it has two
						//normalization factors for the same shell
					NumPrims = Shells[ishell].NumPrims;
					expcr2 = 0.0;
					for (long iprim=0; iprim<NumPrims; iprim++) {
						expcr2 += Shells[ishell].NormCoef[iprim+NumPrims]*
								exp(-r2*Shells[ishell].Exponent[iprim]);
					}
					AOVector[ivec+1] = x*expcr2;
					AOVector[ivec+2] = y*expcr2;
					AOVector[ivec+3] = z*expcr2;
					ivec += 4;
				break;
				case SShell:
					AOVector[ivec] = expcr2;
					ivec += 1;
				break;
				case PShell:
					AOVector[ivec] = x*expcr2;
					AOVector[ivec+1] = y*expcr2;
					AOVector[ivec+2] = z*expcr2;
					ivec += 3;
				break;
				case DShell:
					AOVector[ivec] = x2*expcr2;
					AOVector[ivec+1] = y2*expcr2;
					AOVector[ivec+2] = z2*expcr2;
					AOVector[ivec+3] = sqrt3*x*y*expcr2;
					AOVector[ivec+4] = sqrt3*x*z*expcr2;
					AOVector[ivec+5] = sqrt3*y*z*expcr2;
					ivec += 6;
				break;
				case FShell:
					AOVector[ivec] = x*x2*expcr2;
					AOVector[ivec+1] = y*y2*expcr2;
					AOVector[ivec+2] = z*z2*expcr2;
					AOVector[ivec+3] = sqrt5*x2*y*expcr2;
					AOVector[ivec+4] = sqrt5*x2*z*expcr2;
					AOVector[ivec+5] = sqrt5*x*y2*expcr2;
					AOVector[ivec+6] = sqrt5*y2*z*expcr2;
					AOVector[ivec+7] = sqrt5*x*z2*expcr2;
					AOVector[ivec+8] = sqrt5*y*z2*expcr2;
					AOVector[ivec+9] = sqrt3*sqrt5*x*y*z*expcr2;
					ivec += 10;
				break;
				case GShell:
					AOVector[ivec] = x2*x2*expcr2;
					AOVector[ivec+1] = y2*y2*expcr2;
					AOVector[ivec+2] = z2*z2*expcr2;
					AOVector[ivec+3] = sqrt7*x*x2*y*expcr2;
					AOVector[ivec+4] = sqrt7*x*x2*z*expcr2;
					AOVector[ivec+5] = sqrt7*x*y*y2*expcr2;
					AOVector[ivec+6] = sqrt7*y*y2*z*expcr2;
					AOVector[ivec+7] = sqrt7*x*z*z2*expcr2;
					AOVector[ivec+8] = sqrt7*y*z*z2*expcr2;
					AOVector[ivec+9] = sqrt7*sqrt5*onedsqrt3*x2*y2*expcr2;
					AOVector[ivec+10] = sqrt7*sqrt5*onedsqrt3*x2*z2*expcr2;
					AOVector[ivec+11] = sqrt7*sqrt5*onedsqrt3*y2*z2*expcr2;
					AOVector[ivec+12] = sqrt7*sqrt5*x2*y*z*expcr2;
					AOVector[ivec+13] = sqrt7*sqrt5*x*y2*z*expcr2;
					AOVector[ivec+14] = sqrt7*sqrt5*x*y*z2*expcr2;
					ivec += 15;
				break;
				case HShell:
					AOVector[ivec] = x*x2*x2*expcr2;
					AOVector[ivec+1] = y*y2*y2*expcr2;
					AOVector[ivec+2] = z*z2*z2*expcr2;
					AOVector[ivec+3] = sqrt9*x2*x2*y*expcr2;
					AOVector[ivec+4] = sqrt9*x2*x2*z*expcr2;
					AOVector[ivec+5] = sqrt9*x*y2*y2*expcr2;
					AOVector[ivec+6] = sqrt9*y2*y2*z*expcr2;
					AOVector[ivec+7] = sqrt9*x*z2*z2*expcr2;
					AOVector[ivec+8] = sqrt9*y*z2*z2*expcr2;
					AOVector[ivec+9] = sqrt3*sqrt7*x*x2*y2*expcr2;
					AOVector[ivec+10] = sqrt3*sqrt7*x*x2*z2*expcr2;
					AOVector[ivec+11] = sqrt3*sqrt7*x2*y*y2*expcr2;
					AOVector[ivec+12] = sqrt3*sqrt7*y*y2*z2*expcr2;
					AOVector[ivec+13] = sqrt3*sqrt7*x2*z*z2*expcr2;
					AOVector[ivec+14] = sqrt3*sqrt7*y2*z*z2*expcr2;
					AOVector[ivec+15] = sqrt9*sqrt7*x*x2*y*z*expcr2;
					AOVector[ivec+16] = sqrt9*sqrt7*x*y*y2*z*expcr2;
					AOVector[ivec+17] = sqrt9*sqrt7*x*y*z*z2*expcr2;
					AOVector[ivec+18] = sqrt7*sqrt5*sqrt3*x2*y2*z*expcr2;
					AOVector[ivec+19] = sqrt7*sqrt5*sqrt3*x2*y*z2*expcr2;
					AOVector[ivec+20] = sqrt7*sqrt5*sqrt3*x*y2*z2*expcr2;
					ivec += 21;
					break;
				case IShell:
					AOVector[ivec] = x2*x2*x2*expcr2;
					AOVector[ivec+1] = y2*y2*y2*expcr2;
					AOVector[ivec+2] = z2*z2*z2*expcr2;
					AOVector[ivec+3] = sqrt11*x*x2*x2*y*expcr2;
					AOVector[ivec+4] = sqrt11*x*x2*x2*z*expcr2;
					AOVector[ivec+5] = sqrt11*x*y*y2*y2*expcr2;
					AOVector[ivec+6] = sqrt11*y*y2*y2*z*expcr2;
					AOVector[ivec+7] = sqrt11*x*z*z2*z2*expcr2;
					AOVector[ivec+8] = sqrt11*y*z*z2*z2*expcr2;
					AOVector[ivec+9] = sqrt3*sqrt11*x2*x2*y2*expcr2;
					AOVector[ivec+10] = sqrt3*sqrt11*x2*x2*z2*expcr2;
					AOVector[ivec+11] = sqrt3*sqrt11*x2*y2*y2*expcr2;
					AOVector[ivec+12] = sqrt3*sqrt11*y2*y2*z2*expcr2;
					AOVector[ivec+13] = sqrt3*sqrt11*x2*z2*z2*expcr2;
					AOVector[ivec+14] = sqrt3*sqrt11*y2*z2*z2*expcr2;
					AOVector[ivec+15] = sqrt9*sqrt11*x2*x2*y*z*expcr2;
					AOVector[ivec+16] = sqrt9*sqrt11*x*y2*y2*z*expcr2;
					AOVector[ivec+17] = sqrt9*sqrt11*x*y*z2*z2*expcr2;
					AOVector[ivec+18] = (sqrt3*sqrt7*sqrt11/sqrt5)*x*x2*y*y2*expcr2;
					AOVector[ivec+19] = (sqrt3*sqrt7*sqrt11/sqrt5)*x*x2*z*z2*expcr2;
					AOVector[ivec+20] = (sqrt3*sqrt7*sqrt11/sqrt5)*y*y2*z*z2*expcr2;
					AOVector[ivec+21] = sqrt11*sqrt7*sqrt3*x*x2*y2*z*expcr2;
					AOVector[ivec+22] = sqrt11*sqrt7*sqrt3*x*x2*y*z2*expcr2;
					AOVector[ivec+23] = sqrt11*sqrt7*sqrt3*x2*y*y2*z*expcr2;
					AOVector[ivec+24] = sqrt11*sqrt7*sqrt3*x*y*y2*z2*expcr2;
					AOVector[ivec+25] = sqrt11*sqrt7*sqrt3*x2*y*z*z2*expcr2;
					AOVector[ivec+26] = sqrt11*sqrt7*sqrt3*x*y2*z*z2*expcr2;
					AOVector[ivec+27] = sqrt11*sqrt7*sqrt5*x2*y2*z2*expcr2;
					ivec += 28;
					break;
			}
		}
	}
}
AODensity * Frame::GetAODensity(BasisSet * basis, const long & targetOrbSet) {
	AODensity * result=NULL;

	//If the targetOrbSet < 0 a default will be used, otherwise the target needs to be valid
	if (Orbs.size() > 0) {
		OrbitalRec * t=NULL;
		if (targetOrbSet < 0) {	//pick a default
			std::vector<OrbitalRec *>::const_iterator OrbSet = Orbs.begin();
			while (OrbSet != Orbs.end()) {
				if ((*OrbSet)->getNumOccupiedAlphaOrbitals() > 0) {
					t = (*OrbSet);
				}
				if (t != NULL) break;
				OrbSet++;
			}
		}
		if ((targetOrbSet >= 0)&&(targetOrbSet < Orbs.size())) {
			t = Orbs[targetOrbSet];
			if (t->getNumOccupiedAlphaOrbitals() <= 0) t = NULL;
		}
		if (t != NULL) {
			result = t->GetAODensity(basis, GetNumAtoms());
		}
	}
	return result;
}
