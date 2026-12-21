/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*
	OrbitalsInternal.h

	Private declarations shared by the files that were split out of
	orbitals.cpp: OrbitalRec.cpp, MOAmplitude.cpp, Orb2DSurface.cpp,
	Orb3DSurface.cpp and TEDensity3DSurface.cpp.
*/

#ifndef ORBITALSINTERNAL_H
#define ORBITALSINTERNAL_H

#include "Globals.h"
#include "BasisSet.h"
#include "Math3D.h"
#include <vector>

float CalculateMOAmplitude(float X_value, float Y_value, float Z_value, const mpAtom * const Atoms,
		const BasisSet * const Basis, const float * const MOVector, long NumAtoms, bool UseSphericalHarmonics);
float CalculateMOAmplitude2(float X_value, float Y_value, float Z_value, const mpAtom * const Atoms,
						   const BasisSet * const Basis, const float * const MOVector, long NumAtoms,
							const std::vector<int> * atomScreen, const std::vector<int> * shellScreen, bool UseSphericalHarmonics);
void CalculateAOAmplitudeVector(float X_value, float Y_value, float Z_value, mpAtom *Atoms,
		BasisSet *Basis, float *AOVector, long NumAtoms);
/** Setup a pair of filtering arrays indicating whether there are non-zero MO Vector elements for
 each shell and atom.
 */
void SetupMOScreens(const BasisSet * const Basis, const float * const MOVector, const mpAtom * const Atoms, std::vector<int> & AtomScreen,
					std::vector<int> & ShellScreen, long NumAtoms, std::vector<CPoint3D> & reducedAtomPos,
					std::vector<short> & shellsPerAtom, std::vector<float> & reducedVector, std::vector<int> & shellTypes, std::vector<int> &shellIndex, bool UseSphericalHarmonics);

//This cutoff is in the ballpark. moving it up or down a factor of ten doesn't effect the timing much
inline constexpr double kShellScreenThreshold = 1.0e-6;
// the exponetial cutoff is conservative, but seems to carry most of the savings
inline constexpr double kExpCutoff = -50.0;

#endif

