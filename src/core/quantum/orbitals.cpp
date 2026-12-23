/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*

		Orbitals.cpp
		
		Functions relating to read/writing orbital information
		and for producing orbital and TED grids.
		
		MEP code seperated out - BMB 1/1998
		Removed window dependancies - BMB 4/1998
		Upped the MP thread stack size to 16KB - BMB 9/2000
		Fixed Vec import for more than 500 basis functions - BMB 12/2002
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

const char * ConvertTypeOfWavefunction(const TypeOfWavefunction & t) {
	switch (t) {
		case TypeOfWavefunction::RHF:
			return "RHF";
		case TypeOfWavefunction::UHF:
			return "UHF";
		case TypeOfWavefunction::ROHF:
			return "ROHF";
		case TypeOfWavefunction::GVB:
			return "GVB";
		case TypeOfWavefunction::MCSCF:
			return "MCSCF";
		case TypeOfWavefunction::CI:
			return "CI";
		case TypeOfWavefunction::RHFMP2:
			return "RMP2";
		case TypeOfWavefunction::TDDFT:
			return "TDDFT";
		case TypeOfWavefunction::EOM_CC:
			return "EOM_CC";
		default:
			return "Unknown";
	}
}
bool ConvertTypeOfWavefunction(const char * s, TypeOfWavefunction & t) {
	if (!s || !*s) return false;
	for (int i = 1; i != EnumValue(TypeOfWavefunction::NumberWavefunctionTypes); ++i) {
		if (strcmp(s, ConvertTypeOfWavefunction(static_cast<TypeOfWavefunction>(i))) == 0) {
			t = static_cast<TypeOfWavefunction>(i);
			return true;
		}
	}
	return false;
}
const char * ConvertTypeOfOrbital(const TypeOfOrbital & t) {
	switch (t) {
		case TypeOfOrbital::OptimizedOrbital:
			return "Optimized";
		case TypeOfOrbital::NaturalOrbital:
			return "Natural";
		case TypeOfOrbital::LocalizedOrbital:
			return "Localized";
		case TypeOfOrbital::RuedenbergLocalizedOrbital:
			return "Ruedenberg Localized";
		case TypeOfOrbital::BoysLocalizedOrbital:
			return "Boys Localized";
		case TypeOfOrbital::OrientedLocalizedOrbital:
			return "Oriented Localized";
		case TypeOfOrbital::GuessOrbital:
			return "Initial Guess";
		case TypeOfOrbital::DiabaticMolecularOrbital:
			return "CAS-SCF Diabatic";
		case TypeOfOrbital::NonOrthogonalSVDLocalizedOrbital:
			return "NonOrthogonal SVD";
		case TypeOfOrbital::PPASVDLocalizedOrbital:
			return "PPA SVD";
		case TypeOfOrbital::SVDExternalLocalizedOrbital:
			return "SVD External";
		case TypeOfOrbital::SplitQAExternalLocalizedOrbital:
			return "Split QA Localized";
		case TypeOfOrbital::OrderedExternalLocalizedOrbital:
			return "Ordered External Localized";
		case TypeOfOrbital::VB2000VBOrbital:
			return "VB2000 VB Orbital";
		case TypeOfOrbital::VB2000InitialOrbital:
			return "VB2000 Initial Orbital";
		case TypeOfOrbital::VB2000LocalizedMolecularOrbital:
			return "VB2000 LMOs";
		case TypeOfOrbital::VB2000MolecularOrbital:
			return "VB2000 Molecular Orbitals";
		default:
			return "Unknown";
	}
}
bool ConvertTypeOfOrbital(const char * s, TypeOfOrbital & t) {
	if (!s || !*s) return false;
	for (int i = 1; i != EnumValue(TypeOfOrbital::NumOrbitalTypes); ++i) {
		if (strcmp(s, ConvertTypeOfOrbital(static_cast<TypeOfOrbital>(i))) == 0) {
			t = static_cast<TypeOfOrbital>(i);
			return true;
		}
	}
	return false;
}

