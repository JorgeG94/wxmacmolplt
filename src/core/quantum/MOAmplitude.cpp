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
			int numFunctions=0;
			switch (type) {
				case LShell:
				case SHLShell:
					numFunctions = 4;
					break;
				case SShell:
				case SHSShell:
					numFunctions = 1;
					break;
				case PShell:
				case SHPShell:
					numFunctions = 3;
					break;
				case DShell:
					numFunctions = 6;
					break;
				case FShell:
					numFunctions = 10;
					break;
				case GShell:
					numFunctions = 15;
					break;
				case HShell:
					numFunctions = 21;
					break;
				case IShell:
					numFunctions = 28;
					break;
				case SHDShell:
					numFunctions = 5;
					break;
				case SHFShell:
					numFunctions = 7;
					break;
				case SHGShell:
					numFunctions = 9;
					break;
				case SHHShell:
					numFunctions = 11;
					break;
				case SHIShell:
					numFunctions = 13;
					break;
			}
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
	//Set up normalization constants for d,f,g functions
	float sqrt3 = sqrt(3.0);
	float onedsqrt3 = 1/sqrt3;
	float sqrt5 = sqrt(5.0);
	float sqrt7 = sqrt(7.0);
	float sqrt9 = 3.0;
	float sqrt11 = sqrt(11.0);
	float sqrt13 = sqrt(13.0);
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
			if ((ShellScreen[nshell])==0) {
				shellTypes.push_back(type);
				shellIndex.push_back((int)ishell);
				shellpatom++;
			}
			switch (type) {
				case LShell:
				case SHLShell:
					//The p part of the L shell must be handled seperately since it has two
					//normalization factors for the same shell
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(MOVector[ivec+3]);
					}
					ivec += 4;
					break;
				case SShell:
				case SHSShell:
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
					}
					ivec += 1;
					break;
				case PShell:
				case SHPShell:
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
					}
					ivec += 3;
					break;
				case DShell:
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt3*MOVector[ivec+3]);
						reducedVector.push_back(sqrt3*MOVector[ivec+4]);
						reducedVector.push_back(sqrt3*MOVector[ivec+5]);
					}
					ivec += 6;
					break;
				case FShell:
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt5*MOVector[ivec+3]);
						reducedVector.push_back(sqrt5*MOVector[ivec+4]);
						reducedVector.push_back(sqrt5*MOVector[ivec+5]);
						reducedVector.push_back(sqrt5*MOVector[ivec+6]);
						reducedVector.push_back(sqrt5*MOVector[ivec+7]);
						reducedVector.push_back(sqrt5*MOVector[ivec+8]);
						reducedVector.push_back(sqrt5*sqrt3*MOVector[ivec+9]);
					}
					ivec += 10;
					break;
				case GShell:
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt7*MOVector[ivec+3]);
						reducedVector.push_back(sqrt7*MOVector[ivec+4]);
						reducedVector.push_back(sqrt7*MOVector[ivec+5]);
						reducedVector.push_back(sqrt7*MOVector[ivec+6]);
						reducedVector.push_back(sqrt7*MOVector[ivec+7]);
						reducedVector.push_back(sqrt7*MOVector[ivec+8]);
						reducedVector.push_back(sqrt7*sqrt5*onedsqrt3*MOVector[ivec+9]);
						reducedVector.push_back(sqrt7*sqrt5*onedsqrt3*MOVector[ivec+10]);
						reducedVector.push_back(sqrt7*sqrt5*onedsqrt3*MOVector[ivec+11]);
						reducedVector.push_back(sqrt7*sqrt5*MOVector[ivec+12]);
						reducedVector.push_back(sqrt7*sqrt5*MOVector[ivec+13]);
						reducedVector.push_back(sqrt7*sqrt5*MOVector[ivec+14]);
					}
					ivec += 15;
					break;
				case HShell:
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt9*MOVector[ivec+3]);
						reducedVector.push_back(sqrt9*MOVector[ivec+4]);
						reducedVector.push_back(sqrt9*MOVector[ivec+5]);
						reducedVector.push_back(sqrt9*MOVector[ivec+6]);
						reducedVector.push_back(sqrt9*MOVector[ivec+7]);
						reducedVector.push_back(sqrt9*MOVector[ivec+8]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+9]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+10]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+11]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+12]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+13]);
						reducedVector.push_back(sqrt9*sqrt7*onedsqrt3*MOVector[ivec+14]);
						reducedVector.push_back(sqrt9*sqrt7*MOVector[ivec+15]);
						reducedVector.push_back(sqrt9*sqrt7*MOVector[ivec+16]);
						reducedVector.push_back(sqrt9*sqrt7*MOVector[ivec+17]);
						reducedVector.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*MOVector[ivec+18]);
						reducedVector.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*MOVector[ivec+19]);
						reducedVector.push_back(sqrt9*sqrt7*sqrt5*onedsqrt3*MOVector[ivec+20]);
					}
					ivec += 21;
					break;
				case IShell:
					if ((ShellScreen[nshell])==0) {
						reducedVector.push_back(MOVector[ivec]);
						reducedVector.push_back(MOVector[ivec+1]);
						reducedVector.push_back(MOVector[ivec+2]);
						reducedVector.push_back(sqrt11*MOVector[ivec+3]);
						reducedVector.push_back(sqrt11*MOVector[ivec+4]);
						reducedVector.push_back(sqrt11*MOVector[ivec+5]);
						reducedVector.push_back(sqrt11*MOVector[ivec+6]);
						reducedVector.push_back(sqrt11*MOVector[ivec+7]);
						reducedVector.push_back(sqrt11*MOVector[ivec+8]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+9]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+10]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+11]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+12]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+13]);
						reducedVector.push_back(sqrt11*sqrt3*MOVector[ivec+14]);
						reducedVector.push_back(sqrt11*sqrt9*MOVector[ivec+15]);
						reducedVector.push_back(sqrt11*sqrt9*MOVector[ivec+16]);
						reducedVector.push_back(sqrt11*sqrt9*MOVector[ivec+17]);
						reducedVector.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*MOVector[ivec+18]);
						reducedVector.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*MOVector[ivec+19]);
						reducedVector.push_back(sqrt11*(sqrt3*sqrt7/sqrt5)*MOVector[ivec+20]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+21]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+22]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+23]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+24]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+25]);
						reducedVector.push_back(sqrt11*sqrt3*sqrt7*MOVector[ivec+26]);
						reducedVector.push_back(sqrt11*sqrt5*sqrt7*MOVector[ivec+27]);
					}
					ivec += 28;
					break;
				case SHDShell:	//normallized except for common 1/sqrt(4pi)
					//					VectorSum = sqrt5*(sqrt3*(x*y*MOVector[ivec]+y*z*MOVector[ivec+1])+
					//									   0.5*(3*z2-r2)*MOVector[ivec+2]+
					//									   sqrt3*(x*z*MOVector[ivec+3]+0.5*(x2-y2)*MOVector[ivec+4]));
					reducedVector.push_back(sqrt5*sqrt3*MOVector[ivec]);
					reducedVector.push_back(sqrt5*sqrt3*MOVector[ivec+1]);
					reducedVector.push_back(sqrt5*0.5f*MOVector[ivec+2]);
					reducedVector.push_back(sqrt5*sqrt3*MOVector[ivec+3]);
					reducedVector.push_back(sqrt5*sqrt3*0.5f*MOVector[ivec+4]);
					ivec += 5;
					break;
				case SHFShell:
					//					VectorSum = sqrt7*((sqrt5/sqrt(8.0))*(x*x2-3*x*y2)*MOVector[ivec]+
					//									   (sqrt5*sqrt3*0.5)*(x2-y2)*z*MOVector[ivec+1]+
					//									   (sqrt3/sqrt(8.0))*x*(5*z2-r2)*MOVector[ivec+2]+
					//									   0.5*z*(5*z2-3*r2)*MOVector[ivec+3]+
					//									   (sqrt3/sqrt(8.0))*y*(5*z2-r2)*MOVector[ivec+4]+
					//									   (sqrt5*sqrt3)*x*y*z*MOVector[ivec+5]+
					//									   (sqrt5/sqrt(8.0))*y*(3*x2-y2)*MOVector[ivec+6]);
					reducedVector.push_back(sqrt7*(sqrt5/sqrt(8.0))*MOVector[ivec]);
					reducedVector.push_back(sqrt7*(sqrt5*sqrt3*0.5f)*MOVector[ivec+1]);
					reducedVector.push_back(sqrt7*(sqrt3/sqrt(8.0))*MOVector[ivec+2]);
					reducedVector.push_back(sqrt7*0.5*MOVector[ivec+3]);
					reducedVector.push_back(sqrt7*(sqrt3/sqrt(8.0))*MOVector[ivec+4]);
					reducedVector.push_back(sqrt7*(sqrt5*sqrt3)*MOVector[ivec+5]);
					reducedVector.push_back(sqrt7*(sqrt5/sqrt(8.0))*MOVector[ivec+6]);
					ivec += 7;
					break;
				case SHGShell:
					//					VectorSum = 3*((sqrt5*sqrt7/8.0)*(x2*x2+y2*y2-6*x2*y2)*MOVector[ivec]+
					//								   (sqrt5*sqrt7/sqrt(8.0))*(x2-3*y2)*x*z*MOVector[ivec+1]+
					//								   (sqrt5/4)*(x2-y2)*(7*z2-r2)*MOVector[ivec+2]+
					//								   (sqrt5/sqrt(8.0))*x*z*(7*z2-3*r2)*MOVector[ivec+3]+
					//								   ((35*z2*z2-30*z2*r2+3*r2*r2)/8.0)*MOVector[ivec+4]+
					//								   (sqrt5/sqrt(8.0))*y*z*(7*z2-3*r2)*MOVector[ivec+5]+
					//								   (sqrt5/2)*x*y*(7*z2-r2)*MOVector[ivec+6]+
					//								   (sqrt5*sqrt7/sqrt(8.0))*y*z*(3*x2-y2)*MOVector[ivec+7]+
					//								   (sqrt5*sqrt7/2)*x*y*(x2-y2)*MOVector[ivec+8]);
					reducedVector.push_back(3*(sqrt5*sqrt7/8.0)*MOVector[ivec]);
					reducedVector.push_back(3*(sqrt5*sqrt7/sqrt(8.0))*MOVector[ivec+1]);
					reducedVector.push_back(3*(sqrt5/4.0)*MOVector[ivec+2]);
					reducedVector.push_back(3*(sqrt5/sqrt(8.0))*MOVector[ivec+3]);
					reducedVector.push_back(3.0/8.0*MOVector[ivec+4]);
					reducedVector.push_back(3*(sqrt5/sqrt(8.0))*MOVector[ivec+5]);
					reducedVector.push_back(3*(sqrt5/2.0)*MOVector[ivec+6]);
					reducedVector.push_back(3*(sqrt5*sqrt7/sqrt(8.0))*MOVector[ivec+7]);
					reducedVector.push_back(3*(sqrt5*sqrt7/2.0)*MOVector[ivec+8]);
					ivec += 9;
					break;
				case SHHShell:
				{
					//					VectorSum = sqrt11*0.5*((sqrt9*sqrt7/(4.0*sqrt(2.0)))*(x5+5.0*x*y4-10.0*x3*y2)*MOVector[ivec]+
					//											(sqrt5*sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*z*MOVector[ivec+1]+
					//											(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(x3-3.0*x*y2)*(9*z2-r2)*MOVector[ivec+2]+
					//											(sqrt7*sqrt5*sqrt3/2.0)*(x2-y2)*(3*z3-z*r2)*MOVector[ivec+3]+
					//											(sqrt5*sqrt3/4.0)*x*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+4]+
					//											((63*z5-70*z3*r2+15*z*r2*r2)/4.0)*MOVector[ivec+5]+
					//											(sqrt5*sqrt3/4.0)*y*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+6]+
					//											(sqrt7*sqrt5*sqrt3)*x*y*z*(3*z2-r2)*MOVector[ivec+7]+
					//											(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(3.0*x2*y-y3)*(9*z2-r2)*MOVector[ivec+8]+
					//											(sqrt5*sqrt7*sqrt9/4.0)*(x2*y-y3)*x*z*MOVector[ivec+9]+
					//											(sqrt9*sqrt7/(4.0*sqrt(2.0)))*(5*x4*y-10.0*x2*y3+y5)*MOVector[ivec+10]);
					reducedVector.push_back(sqrt11*0.5*(sqrt9*sqrt7/(4.0*sqrt(2.0)))*MOVector[ivec]);
					reducedVector.push_back(sqrt11*0.5*(sqrt5*sqrt7*sqrt9/4.0)*MOVector[ivec+1]);
					reducedVector.push_back(sqrt11*0.5*(sqrt5*sqrt7/(4.0*sqrt(2.0)))*MOVector[ivec+2]);
					reducedVector.push_back(sqrt11*0.5*(sqrt7*sqrt5*sqrt3/2.0)*MOVector[ivec+3]);
					reducedVector.push_back(sqrt11*0.5*(sqrt5*sqrt3/4.0)*MOVector[ivec+4]);
					reducedVector.push_back(sqrt11*0.5*0.25*MOVector[ivec+5]);
					reducedVector.push_back(sqrt11*0.5*(sqrt5*sqrt3/4.0)*MOVector[ivec+6]);
					reducedVector.push_back(sqrt11*0.5*(sqrt7*sqrt5*sqrt3)*MOVector[ivec+7]);
					reducedVector.push_back(sqrt11*0.5*(sqrt5*sqrt7/(4.0*sqrt(2.0)))*MOVector[ivec+8]);
					reducedVector.push_back(sqrt11*0.5*(sqrt5*sqrt7*sqrt9/4.0)*MOVector[ivec+9]);
					reducedVector.push_back(sqrt11*0.5*(sqrt9*sqrt7/(4.0*sqrt(2.0)))*MOVector[ivec+10]);
					ivec += 11;
				}
					break;
				case SHIShell:
				{
					//					float x3 = x*x2;
					//					float x4 = x2*x2;
					//					float x6 = x3*x3;
					//					float y3 = y*y2;
					//					float y4 = y2*y2;
					//					float y6 = y3*y3;
					//					float z3 = z*z2;
					//					float z4 = z2*z2;
					//					float z6 = z3*z3;
					//					VectorSum = sqrt13*0.25*((sqrt11*sqrt7*sqrt3/(4.0*sqrt(2.0)))*(x6-15.0*x4*y2+15*x2*y4-y6)*MOVector[ivec]+
					//											 (sqrt7*sqrt9*sqrt11/sqrt(8.0))*x*z*(x4-10.0*x2*y2+5.0*y4)*z*MOVector[ivec+1]+
					//											 (sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*(11*z2-r2)*MOVector[ivec+2]+
					//											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(x3-3.0*x*y2)*MOVector[ivec+3]+
					//											 (sqrt7*sqrt5*sqrt3/sqrt(32.0))*(x2-y2)*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+4]+
					//											 (sqrt7*sqrt3/2.0)*x*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+5]+
					//											 ((231*z6-315*z4*r2+105*z2*r2*r2-5.0*r2*r2*r2)/4.0)*MOVector[ivec+6]+
					//											 (sqrt7*sqrt3/2.0)*y*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+7]+
					//											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*x*y*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+8]+
					//											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(3*x2*y-y3)*MOVector[ivec+9]+
					//											 (sqrt7*sqrt9)*x*y*(x2-y2)*(11*z2-r2)*MOVector[ivec+10]+
					//											 (sqrt7*sqrt9*sqrt11/sqrt(8.0))*(y4+5*x4-10*x2*y2)*y*z*MOVector[ivec+11]+
					//											 (sqrt11*sqrt7*sqrt3/sqrt(8.0))*x*y*(3*x4-10.0*x2*y2+3*y4)*MOVector[ivec+12]);
					reducedVector.push_back(sqrt13*0.25*(sqrt11*sqrt7*sqrt3/(4.0*sqrt(2.0)))*MOVector[ivec]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt9*sqrt11/sqrt(8.0))*MOVector[ivec+1]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt9/4.0)*MOVector[ivec+2]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(8.0))*MOVector[ivec+3]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(32.0))*MOVector[ivec+4]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt3/2.0)*MOVector[ivec+5]);
					reducedVector.push_back(sqrt13*0.25*0.25*MOVector[ivec+6]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt3/2.0)*MOVector[ivec+7]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(8.0))*MOVector[ivec+8]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt5*sqrt3/sqrt(8.0))*MOVector[ivec+9]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt9)*MOVector[ivec+10]);
					reducedVector.push_back(sqrt13*0.25*(sqrt7*sqrt9*sqrt11/sqrt(8.0))*MOVector[ivec+11]);
					reducedVector.push_back(sqrt13*0.25*(sqrt11*sqrt7*sqrt3/sqrt(8.0))*MOVector[ivec+12]);
					ivec += 13;
				}
					break;
			}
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
	long ivec = 0, NumPrims;
	float	x, y, z, x2, y2, z2, r2, VectorSum, tempSum, expcr2, Amplitude=0.0;
//	float	r=0;
	const std::vector<BasisShell> & Shells=Basis->Shells;

		//Set up normalization constants for d,f,g functions
	float sqrt3 = sqrt(3.0);
	float onedsqrt3 = 1/sqrt3;
	float sqrt5 = sqrt(5.0);
	float sqrt7 = sqrt(7.0);
	float sqrt9 = 3.0;
	float sqrt11 = sqrt(11.0);
	float sqrt13 = sqrt(13.0);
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
	//	if (UseSphericalHarmonics) r = sqrt(r2);
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
				//Now multiply by the appropriate x, y, z factors
			int	type = Shells[ishell].ShellType;
			if (UseSphericalHarmonics) type += 10;
			switch (type) {
				case LShell:
				case SHLShell:
						//The p part of the L shell must be handled seperately since it has two
						//normalization factors for the same shell
					VectorSum =	x*MOVector[ivec+1]+y*MOVector[ivec+2]+z*MOVector[ivec+3];
					if (fabs(VectorSum) > 1.0e-6) {
						NumPrims = Shells[ishell].NumPrims;
						expcr2 = 0.0;
						for (long iprim=0; iprim<NumPrims; iprim++) {
							expcr2 += Shells[ishell].NormCoef[iprim+NumPrims]*
									exp(-r2*Shells[ishell].Exponent[iprim]);
						}
						Amplitude += expcr2*VectorSum;
					}
					VectorSum = MOVector[ivec];
					ivec += 4;
				break;
				case SShell:
				case SHSShell:
					VectorSum = MOVector[ivec];
					ivec += 1;
				break;
				case PShell:
				case SHPShell:
					VectorSum = x*MOVector[ivec];
					VectorSum += y*MOVector[ivec+1];
					VectorSum += z*MOVector[ivec+2];
					ivec += 3;
				break;
				case DShell:
					VectorSum = x2*MOVector[ivec];
					VectorSum += y2*MOVector[ivec+1];
					VectorSum += z2*MOVector[ivec+2];
					// unrolled sqrt3(xy vec[+3] + xz vec[+4] + yz vec[+5])
					tempSum = x*y*MOVector[ivec+3];
					tempSum += x*z*MOVector[ivec+4];
					tempSum += y*z*MOVector[ivec+5];
					tempSum *= sqrt3;
					VectorSum += tempSum;
					ivec += 6;
				break;
				case FShell:
					VectorSum = x*x2*MOVector[ivec]+y*y2*MOVector[ivec+1]+
								z*z2*MOVector[ivec+2]+sqrt5*(x2*y*MOVector[ivec+3]+
								x2*z*MOVector[ivec+4]+x*y2*MOVector[ivec+5]+
								y2*z*MOVector[ivec+6]+x*z2*MOVector[ivec+7]+
								y*z2*MOVector[ivec+8]+sqrt3*x*y*z*MOVector[ivec+9]);
					ivec += 10;
				break;
				case GShell:
					VectorSum = x2*x2*MOVector[ivec]+y2*y2*MOVector[ivec+1]+
								z2*z2*MOVector[ivec+2]+sqrt7*
								(x*x2*y*MOVector[ivec+3]+x*x2*z*MOVector[ivec+4]+
								x*y*y2*MOVector[ivec+5]+y*y2*z*MOVector[ivec+6]+
								x*z*z2*MOVector[ivec+7]+y*z*z2*MOVector[ivec+8]+
								sqrt5*(onedsqrt3*(x2*y2*MOVector[ivec+9]+
								x2*z2*MOVector[ivec+10]+y2*z2*MOVector[ivec+11])+
								x2*y*z*MOVector[ivec+12]+x*y2*z*MOVector[ivec+13]+
								x*y*z2*MOVector[ivec+14]));
					ivec += 15;
				break;
				case HShell:
					VectorSum = x*x2*x2*MOVector[ivec]+y*y2*y2*MOVector[ivec+1]+
								z*z2*z2*MOVector[ivec+2]+
								sqrt9*(x2*x2*y*MOVector[ivec+3]+x2*x2*z*MOVector[ivec+4]+
								 x*y2*y2*MOVector[ivec+5]+y2*y2*z*MOVector[ivec+6]+
								 x*z2*z2*MOVector[ivec+7]+y*z2*z2*MOVector[ivec+8]+
								 sqrt7*(onedsqrt3*(x*x2*y2*MOVector[ivec+9]+
										x*x2*z2*MOVector[ivec+10]+x2*y2*y*MOVector[ivec+11]+
										y2*y*z2*MOVector[ivec+12]+x2*z*z2*MOVector[ivec+13]+
										y2*z*z2*MOVector[ivec+14])+
										x*x2*y*z*MOVector[ivec+15]+x*y*y2*z*MOVector[ivec+16]+
										x*y*z*z2*MOVector[ivec+17]+
								sqrt5*onedsqrt3*(x2*y2*z*MOVector[ivec+18]+x2*y*z2*MOVector[ivec+19]+
												 x*y2*z2*MOVector[ivec+20])));
					ivec += 21;
					break;
				case IShell:
					VectorSum = x2*x2*x2*MOVector[ivec]+y2*y2*y2*MOVector[ivec+1]+
								z2*z2*z2*MOVector[ivec+2]+
								sqrt11*(x*x2*x2*y*MOVector[ivec+3]+x*x2*x2*z*MOVector[ivec+4]+
										x*y*y2*y2*MOVector[ivec+5]+y*y2*y2*z*MOVector[ivec+6]+
										x*z*z2*z2*MOVector[ivec+7]+y*z*z2*z2*MOVector[ivec+8]+
									sqrt3*(x2*x2*y2*MOVector[ivec+9]+x2*x2*z2*MOVector[ivec+10]+
										x2*y2*y2*MOVector[ivec+11]+y2*y2*z2*MOVector[ivec+12]+
										x2*z2*z2*MOVector[ivec+13]+y2*z2*z2*MOVector[ivec+14])+
									sqrt9*(x2*x2*y*z*MOVector[ivec+15]+x*y2*y2*z*MOVector[ivec+16]+
										x*y*z2*z2*MOVector[ivec+17])+
									(sqrt3*sqrt7/sqrt5)*(x*x2*y*y2*MOVector[ivec+18]+
										x*x2*z*z2*MOVector[ivec+19]+y*y2*z*z2*MOVector[ivec+20])+
									sqrt3*sqrt7*(x*x2*y2*z*MOVector[ivec+21]+x*x2*y*z2*MOVector[ivec+22]+
										x2*y*y2*z*MOVector[ivec+23]+x*y*y2*z2*MOVector[ivec+24]+
										x2*y*z*z2*MOVector[ivec+25]+x*y2*z*z2*MOVector[ivec+26])+
									sqrt5*sqrt7*x2*y2*z2*MOVector[ivec+27]);
					ivec += 28;
					break;
				case SHDShell:	//normallized except for common 1/sqrt(4pi)
					VectorSum = sqrt5*(sqrt3*(x*y*MOVector[ivec]+y*z*MOVector[ivec+1])+
								0.5*(3*z2-r2)*MOVector[ivec+2]+
								sqrt3*(x*z*MOVector[ivec+3]+0.5*(x2-y2)*MOVector[ivec+4]));
					ivec += 5;
				break;
				case SHFShell:
					VectorSum = sqrt7*((sqrt5/sqrt(8.0))*(x*x2-3*x*y2)*MOVector[ivec]+
								(sqrt5*sqrt3*0.5)*(x2-y2)*z*MOVector[ivec+1]+
								(sqrt3/sqrt(8.0))*x*(5*z2-r2)*MOVector[ivec+2]+
								0.5*z*(5*z2-3*r2)*MOVector[ivec+3]+
								(sqrt3/sqrt(8.0))*y*(5*z2-r2)*MOVector[ivec+4]+
								(sqrt5*sqrt3)*x*y*z*MOVector[ivec+5]+
								(sqrt5/sqrt(8.0))*y*(3*x2-y2)*MOVector[ivec+6]);
					ivec += 7;
				break;
				case SHGShell:
					VectorSum = 3*((sqrt5*sqrt7/8.0)*(x2*x2+y2*y2-6*x2*y2)*MOVector[ivec]+
								(sqrt5*sqrt7/sqrt(8.0))*(x2-3*y2)*x*z*MOVector[ivec+1]+
								(sqrt5/4)*(x2-y2)*(7*z2-r2)*MOVector[ivec+2]+
								(sqrt5/sqrt(8.0))*x*z*(7*z2-3*r2)*MOVector[ivec+3]+
								((35*z2*z2-30*z2*r2+3*r2*r2)/8.0)*MOVector[ivec+4]+
								(sqrt5/sqrt(8.0))*y*z*(7*z2-3*r2)*MOVector[ivec+5]+
								(sqrt5/2)*x*y*(7*z2-r2)*MOVector[ivec+6]+
								(sqrt5*sqrt7/sqrt(8.0))*y*z*(3*x2-y2)*MOVector[ivec+7]+
								(sqrt5*sqrt7/2)*x*y*(x2-y2)*MOVector[ivec+8]);
					ivec += 9;
				break;
				case SHHShell:
				{
					float x3 = x*x2;
					float x4 = x2*x2;
					float x5 = x2*x3;
					float y3 = y*y2;
					float y4 = y2*y2;
					float y5 = y2*y3;
					float z3 = z*z2;
					float z4 = z2*z2;
					float z5 = z2*z3;
					VectorSum = sqrt11*0.5*((sqrt9*sqrt7/(4.0*sqrt(2.0)))*(x5+5.0*x*y4-10.0*x3*y2)*MOVector[ivec]+
								(sqrt5*sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*z*MOVector[ivec+1]+
								(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(x3-3.0*x*y2)*(9*z2-r2)*MOVector[ivec+2]+
								(sqrt7*sqrt5*sqrt3/2.0)*(x2-y2)*(3*z3-z*r2)*MOVector[ivec+3]+
								(sqrt5*sqrt3/4.0)*x*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+4]+
								((63*z5-70*z3*r2+15*z*r2*r2)/4.0)*MOVector[ivec+5]+
								(sqrt5*sqrt3/4.0)*y*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+6]+
								(sqrt7*sqrt5*sqrt3)*x*y*z*(3*z2-r2)*MOVector[ivec+7]+
								(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(3.0*x2*y-y3)*(9*z2-r2)*MOVector[ivec+8]+
								(sqrt5*sqrt7*sqrt9/4.0)*(x2*y-y3)*x*z*MOVector[ivec+9]+
								(sqrt9*sqrt7/(4.0*sqrt(2.0)))*(5*x4*y-10.0*x2*y3+y5)*MOVector[ivec+10]);
					ivec += 11;
				}
					break;
				case SHIShell:
				{
					float x3 = x*x2;
					float x4 = x2*x2;
					float x6 = x3*x3;
					float y3 = y*y2;
					float y4 = y2*y2;
					float y6 = y3*y3;
					float z3 = z*z2;
					float z4 = z2*z2;
					float z6 = z3*z3;
					VectorSum = sqrt13*0.25*((sqrt11*sqrt7*sqrt3/(4.0*sqrt(2.0)))*(x6-15.0*x4*y2+15*x2*y4-y6)*MOVector[ivec]+
								(sqrt7*sqrt9*sqrt11/sqrt(8.0))*x*z*(x4-10.0*x2*y2+5.0*y4)*z*MOVector[ivec+1]+
								(sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*(11*z2-r2)*MOVector[ivec+2]+
								(sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(x3-3.0*x*y2)*MOVector[ivec+3]+
								(sqrt7*sqrt5*sqrt3/sqrt(32.0))*(x2-y2)*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+4]+
								(sqrt7*sqrt3/2.0)*x*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+5]+
								((231*z6-315*z4*r2+105*z2*r2*r2-5.0*r2*r2*r2)/4.0)*MOVector[ivec+6]+
								(sqrt7*sqrt3/2.0)*y*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+7]+
								(sqrt7*sqrt5*sqrt3/sqrt(8.0))*x*y*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+8]+
								(sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(3*x2*y-y3)*MOVector[ivec+9]+
								(sqrt7*sqrt9)*x*y*(x2-y2)*(11*z2-r2)*MOVector[ivec+10]+
								(sqrt7*sqrt9*sqrt11/sqrt(8.0))*(y4+5*x4-10*x2*y2)*y*z*MOVector[ivec+11]+
								(sqrt11*sqrt7*sqrt3/sqrt(8.0))*x*y*(3*x4-10.0*x2*y2+3*y4)*MOVector[ivec+12]);
					ivec += 13;
				}
					break;
			}
				//Only calculate the exponential if the vector is large enough
			if (fabs(VectorSum) > 1.0e-6) {
				expcr2 = 0.0;
					//Form contracted exponential
				for (long iprim=0; iprim<Shells[ishell].NumPrims; iprim++) {
					expcr2 += Shells[ishell].NormCoef[iprim]*
							exp(-r2*Shells[ishell].Exponent[iprim]);
				}
				Amplitude += expcr2*VectorSum;
			}
		}
	}
	return Amplitude;
}
//Computes the MO Amplitude at the specified x,y,z
float CalculateMOAmplitude2(float X_value, float Y_value, float Z_value, const mpAtom * const Atoms,
						   const BasisSet * const Basis, const float * const MOVector, long NumAtoms, 
							const std::vector<int> * atomScreen, const std::vector<int> * shellScreen, bool UseSphericalHarmonics) {
	
	//This shows some promisebut the results are not correct as skipped shells are not skipped in the MOVector properly
	long ivec = 0, NumPrims;
	float	x, y, z, x2, y2, z2, r=0, r2, VectorSum, tempSum, expcr2, Amplitude=0.0;
	const std::vector<BasisShell> & Shells=Basis->Shells;
	
	//Set up normalization constants for d,f,g functions
	float sqrt3 = sqrt(3.0);
	float onedsqrt3 = 1/sqrt3;
	float sqrt5 = sqrt(5.0);
	float sqrt7 = sqrt(7.0);
	float sqrt9 = 3.0;
	float sqrt11 = sqrt(11.0);
	float sqrt13 = sqrt(13.0);
	int nShell=0;
	//loop over the atoms/shells
	for (long iatom=0; iatom<NumAtoms; iatom++) {
		if (iatom >= Basis->MapLength) continue;	// no basis functions (EFP, MM atoms)
		if ((*atomScreen)[iatom]) {
			nShell += Basis->BasisMap[2*iatom+1] - Basis->BasisMap[2*iatom];
			ivec+=(*atomScreen)[iatom];
			continue;
		}
		x = X_value - Atoms[iatom].Position.x*kAng2BohrConversion;
		y = Y_value - Atoms[iatom].Position.y*kAng2BohrConversion;
		z = Z_value - Atoms[iatom].Position.z*kAng2BohrConversion;
		x2 = x*x;
		y2 = y*y;
		z2 = z*z;
		r2 = x2+y2+z2;
		if (UseSphericalHarmonics) r = sqrt(r2);
		for (long ishell=Basis->BasisMap[2*iatom]; ishell<=Basis->BasisMap[2*iatom+1]; ishell++) {
			nShell++;
			if ((*shellScreen)[nShell-1]) {
				ivec += (*shellScreen)[nShell-1];
				continue;
			}
			//Now multiply by the appropriate x, y, z factors
			int	type = Shells[ishell].ShellType;
			if (UseSphericalHarmonics) type += 10;
			switch (type) {
				case LShell:
				case SHLShell:
					//The p part of the L shell must be handled seperately since it has two
					//normalization factors for the same shell
					VectorSum =	x*MOVector[ivec+1]+y*MOVector[ivec+2]+z*MOVector[ivec+3];
					if (fabs(VectorSum) > kShellScreenThreshold) {
						NumPrims = Shells[ishell].NumPrims;
						expcr2 = 0.0;
						for (long iprim=0; iprim<NumPrims; iprim++) {
							float exptemp = -r2*Shells[ishell].Exponent[iprim];
							if (exptemp > kExpCutoff) {
								expcr2 += Shells[ishell].NormCoef[iprim+NumPrims]*
								expf(exptemp);
							}
//							expcr2 += Shells[ishell].NormCoef[iprim+NumPrims]*
//							expf(-r2*Shells[ishell].Exponent[iprim]);
						}
						Amplitude += expcr2*VectorSum;
					}
					VectorSum = MOVector[ivec];
					ivec += 4;
					break;
				case SShell:
				case SHSShell:
					VectorSum = MOVector[ivec];
					ivec += 1;
					break;
				case PShell:
				case SHPShell:
					VectorSum = x*MOVector[ivec];
					VectorSum += y*MOVector[ivec+1];
					VectorSum += z*MOVector[ivec+2];
					ivec += 3;
					break;
				case DShell:
					VectorSum = x2*MOVector[ivec];
					VectorSum += y2*MOVector[ivec+1];
					VectorSum += z2*MOVector[ivec+2];
					// unrolled sqrt3(xy vec[+3] + xz vec[+4] + yz vec[+5])
					tempSum = x*y*MOVector[ivec+3];
					tempSum += x*z*MOVector[ivec+4];
					tempSum += y*z*MOVector[ivec+5];
					tempSum *= sqrt3;
					VectorSum += tempSum;
					ivec += 6;
					break;
				case FShell:
					VectorSum = x*x2*MOVector[ivec]+y*y2*MOVector[ivec+1]+
					z*z2*MOVector[ivec+2]+sqrt5*(x2*y*MOVector[ivec+3]+
												 x2*z*MOVector[ivec+4]+x*y2*MOVector[ivec+5]+
												 y2*z*MOVector[ivec+6]+x*z2*MOVector[ivec+7]+
												 y*z2*MOVector[ivec+8]+sqrt3*x*y*z*MOVector[ivec+9]);
					ivec += 10;
					break;
				case GShell:
					VectorSum = x2*x2*MOVector[ivec]+y2*y2*MOVector[ivec+1]+
					z2*z2*MOVector[ivec+2]+sqrt7*
					(x*x2*y*MOVector[ivec+3]+x*x2*z*MOVector[ivec+4]+
					 x*y*y2*MOVector[ivec+5]+y*y2*z*MOVector[ivec+6]+
					 x*z*z2*MOVector[ivec+7]+y*z*z2*MOVector[ivec+8]+
					 sqrt5*(onedsqrt3*(x2*y2*MOVector[ivec+9]+
									   x2*z2*MOVector[ivec+10]+y2*z2*MOVector[ivec+11])+
							x2*y*z*MOVector[ivec+12]+x*y2*z*MOVector[ivec+13]+
							x*y*z2*MOVector[ivec+14]));
					ivec += 15;
					break;
				case HShell:
					VectorSum = x*x2*x2*MOVector[ivec]+y*y2*y2*MOVector[ivec+1]+
					z*z2*z2*MOVector[ivec+2]+
					sqrt9*(x2*x2*y*MOVector[ivec+3]+x2*x2*z*MOVector[ivec+4]+
						   x*y2*y2*MOVector[ivec+5]+y2*y2*z*MOVector[ivec+6]+
						   x*z2*z2*MOVector[ivec+7]+y*z2*z2*MOVector[ivec+8]+
						   sqrt7*(onedsqrt3*(x*x2*y2*MOVector[ivec+9]+
											 x*x2*z2*MOVector[ivec+10]+x2*y2*y*MOVector[ivec+11]+
											 y2*y*z2*MOVector[ivec+12]+x2*z*z2*MOVector[ivec+13]+
											 y2*z*z2*MOVector[ivec+14])+
								  x*x2*y*z*MOVector[ivec+15]+x*y*y2*z*MOVector[ivec+16]+
								  x*y*z*z2*MOVector[ivec+17]+
								  sqrt5*onedsqrt3*(x2*y2*z*MOVector[ivec+18]+x2*y*z2*MOVector[ivec+19]+
												   x*y2*z2*MOVector[ivec+20])));
					ivec += 21;
					break;
				case IShell:
					VectorSum = x2*x2*x2*MOVector[ivec]+y2*y2*y2*MOVector[ivec+1]+
					z2*z2*z2*MOVector[ivec+2]+
					sqrt11*(x*x2*x2*y*MOVector[ivec+3]+x*x2*x2*z*MOVector[ivec+4]+
							x*y*y2*y2*MOVector[ivec+5]+y*y2*y2*z*MOVector[ivec+6]+
							x*z*z2*z2*MOVector[ivec+7]+y*z*z2*z2*MOVector[ivec+8]+
							sqrt3*(x2*x2*y2*MOVector[ivec+9]+x2*x2*z2*MOVector[ivec+10]+
								   x2*y2*y2*MOVector[ivec+11]+y2*y2*z2*MOVector[ivec+12]+
								   x2*z2*z2*MOVector[ivec+13]+y2*z2*z2*MOVector[ivec+14])+
							sqrt9*(x2*x2*y*z*MOVector[ivec+15]+x*y2*y2*z*MOVector[ivec+16]+
								   x*y*z2*z2*MOVector[ivec+17])+
							(sqrt3*sqrt7/sqrt5)*(x*x2*y*y2*MOVector[ivec+18]+
												 x*x2*z*z2*MOVector[ivec+19]+y*y2*z*z2*MOVector[ivec+20])+
							sqrt3*sqrt7*(x*x2*y2*z*MOVector[ivec+21]+x*x2*y*z2*MOVector[ivec+22]+
										 x2*y*y2*z*MOVector[ivec+23]+x*y*y2*z2*MOVector[ivec+24]+
										 x2*y*z*z2*MOVector[ivec+25]+x*y2*z*z2*MOVector[ivec+26])+
							sqrt5*sqrt7*x2*y2*z2*MOVector[ivec+27]);
					ivec += 28;
					break;
				case SHDShell:	//normallized except for common 1/sqrt(4pi)
					VectorSum = sqrt5*(sqrt3*(x*y*MOVector[ivec]+y*z*MOVector[ivec+1])+
									   0.5*(3*z2-r2)*MOVector[ivec+2]+
									   sqrt3*(x*z*MOVector[ivec+3]+0.5*(x2-y2)*MOVector[ivec+4]));
					ivec += 5;
					break;
				case SHFShell:
					VectorSum = sqrt7*((sqrt5/sqrt(8.0))*(x*x2-3*x*y2)*MOVector[ivec]+
									   (sqrt5*sqrt3*0.5)*(x2-y2)*z*MOVector[ivec+1]+
									   (sqrt3/sqrt(8.0))*x*(5*z2-r2)*MOVector[ivec+2]+
									   0.5*z*(5*z2-3*r2)*MOVector[ivec+3]+
									   (sqrt3/sqrt(8.0))*y*(5*z2-r2)*MOVector[ivec+4]+
									   (sqrt5*sqrt3)*x*y*z*MOVector[ivec+5]+
									   (sqrt5/sqrt(8.0))*y*(3*x2-y2)*MOVector[ivec+6]);
					ivec += 7;
					break;
				case SHGShell:
					VectorSum = 3*((sqrt5*sqrt7/8.0)*(x2*x2+y2*y2-6*x2*y2)*MOVector[ivec]+
								   (sqrt5*sqrt7/sqrt(8.0))*(x2-3*y2)*x*z*MOVector[ivec+1]+
								   (sqrt5/4)*(x2-y2)*(7*z2-r2)*MOVector[ivec+2]+
								   (sqrt5/sqrt(8.0))*x*z*(7*z2-3*r2)*MOVector[ivec+3]+
								   ((35*z2*z2-30*z2*r2+3*r2*r2)/8.0)*MOVector[ivec+4]+
								   (sqrt5/sqrt(8.0))*y*z*(7*z2-3*r2)*MOVector[ivec+5]+
								   (sqrt5/2)*x*y*(7*z2-r2)*MOVector[ivec+6]+
								   (sqrt5*sqrt7/sqrt(8.0))*y*z*(3*x2-y2)*MOVector[ivec+7]+
								   (sqrt5*sqrt7/2)*x*y*(x2-y2)*MOVector[ivec+8]);
					ivec += 9;
					break;
				case SHHShell:
				{
					float x3 = x*x2;
					float x4 = x2*x2;
					float x5 = x2*x3;
					float y3 = y*y2;
					float y4 = y2*y2;
					float y5 = y2*y3;
					float z3 = z*z2;
					float z4 = z2*z2;
					float z5 = z2*z3;
					VectorSum = sqrt11*0.5*((sqrt9*sqrt7/(4.0*sqrt(2.0)))*(x5+5.0*x*y4-10.0*x3*y2)*MOVector[ivec]+
											(sqrt5*sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*z*MOVector[ivec+1]+
											(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(x3-3.0*x*y2)*(9*z2-r2)*MOVector[ivec+2]+
											(sqrt7*sqrt5*sqrt3/2.0)*(x2-y2)*(3*z3-z*r2)*MOVector[ivec+3]+
											(sqrt5*sqrt3/4.0)*x*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+4]+
											((63*z5-70*z3*r2+15*z*r2*r2)/4.0)*MOVector[ivec+5]+
											(sqrt5*sqrt3/4.0)*y*(21*z4-14.0*z2*r2+r2*r2)*MOVector[ivec+6]+
											(sqrt7*sqrt5*sqrt3)*x*y*z*(3*z2-r2)*MOVector[ivec+7]+
											(sqrt5*sqrt7/(4.0*sqrt(2.0)))*(3.0*x2*y-y3)*(9*z2-r2)*MOVector[ivec+8]+
											(sqrt5*sqrt7*sqrt9/4.0)*(x2*y-y3)*x*z*MOVector[ivec+9]+
											(sqrt9*sqrt7/(4.0*sqrt(2.0)))*(5*x4*y-10.0*x2*y3+y5)*MOVector[ivec+10]);
					ivec += 11;
				}
					break;
				case SHIShell:
				{
					float x3 = x*x2;
					float x4 = x2*x2;
					float x6 = x3*x3;
					float y3 = y*y2;
					float y4 = y2*y2;
					float y6 = y3*y3;
					float z3 = z*z2;
					float z4 = z2*z2;
					float z6 = z3*z3;
					VectorSum = sqrt13*0.25*((sqrt11*sqrt7*sqrt3/(4.0*sqrt(2.0)))*(x6-15.0*x4*y2+15*x2*y4-y6)*MOVector[ivec]+
											 (sqrt7*sqrt9*sqrt11/sqrt(8.0))*x*z*(x4-10.0*x2*y2+5.0*y4)*z*MOVector[ivec+1]+
											 (sqrt7*sqrt9/4.0)*(x4-6.0*x2*y2+y4)*(11*z2-r2)*MOVector[ivec+2]+
											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(x3-3.0*x*y2)*MOVector[ivec+3]+
											 (sqrt7*sqrt5*sqrt3/sqrt(32.0))*(x2-y2)*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+4]+
											 (sqrt7*sqrt3/2.0)*x*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+5]+
											 ((231*z6-315*z4*r2+105*z2*r2*r2-5.0*r2*r2*r2)/4.0)*MOVector[ivec+6]+
											 (sqrt7*sqrt3/2.0)*y*z*(33*z4-30.0*z2*r2+5.0*r2*r2)*MOVector[ivec+7]+
											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*x*y*(33*z4-18.0*z2*r2+r2*r2)*MOVector[ivec+8]+
											 (sqrt7*sqrt5*sqrt3/sqrt(8.0))*z*(11*z2-3*r2)*(3*x2*y-y3)*MOVector[ivec+9]+
											 (sqrt7*sqrt9)*x*y*(x2-y2)*(11*z2-r2)*MOVector[ivec+10]+
											 (sqrt7*sqrt9*sqrt11/sqrt(8.0))*(y4+5*x4-10*x2*y2)*y*z*MOVector[ivec+11]+
											 (sqrt11*sqrt7*sqrt3/sqrt(8.0))*x*y*(3*x4-10.0*x2*y2+3*y4)*MOVector[ivec+12]);
					ivec += 13;
				}
					break;
			}
			//Only calculate the exponential if the vector is large enough
			if (fabs(VectorSum) > kShellScreenThreshold) {
				expcr2 = 0.0;
				//Form contracted exponential
				for (long iprim=0; iprim<Shells[ishell].NumPrims; iprim++) {
					float exptemp = -r2*Shells[ishell].Exponent[iprim];
					if (exptemp > kExpCutoff) {
						expcr2 += Shells[ishell].NormCoef[iprim]*
						expf(exptemp);
					}
//					expcr2 += Shells[ishell].NormCoef[iprim]*
//					expf(-r2*Shells[ishell].Exponent[iprim]);
				}
				Amplitude += expcr2*VectorSum;
			}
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
