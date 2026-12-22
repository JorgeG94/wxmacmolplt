/*
 * What a program computed for one geometry that is read as a spectrum:
 * electronic excitations (UV-vis) and NMR shieldings and spin-spin couplings.
 * Plain values; Frame holds one, and Spectrum.h turns it into lines and curves.
 */

#ifndef SPECTRUMDATA_H
#define SPECTRUMDATA_H

#include <cstddef>
#include <string>
#include <vector>

namespace mmp {

/// One excited state, seen from the ground state.
struct ElectronicState {
	long number = 0;       ///< as the program counts its roots, from 1
	double energyEv = 0.0; ///< excitation energy
	double oscillatorStrength = 0.0;
	std::string spin; ///< "singlet", "triplet", ...; empty if the file does not say
};

/// The NMR shielding of one nucleus, ppm.
struct NmrShielding {
	double isotropic = 0.0;
	double anisotropy = 0.0;
};

/**
 * The per-atom lists are in the order of the atoms of the frame that holds
 * them, so the frame discards everything when its atom list changes.
 */
struct SpectrumData {
	std::vector<ElectronicState> states;
	std::vector<NmrShielding> shieldings; ///< empty or one per atom
	std::vector<double> couplings;        ///< empty or atoms x atoms, Hz, symmetric
	/// The isotope each coupling is quoted for ("13C"), empty or one per atom;
	/// "" for an atom without one.
	std::vector<std::string> isotopes;

	bool Empty() const {
		return states.empty() && shieldings.empty() && couplings.empty() && isotopes.empty();
	}

	/// Whether the per-atom lists have the sizes of this many atoms.
	bool FitsAtoms(std::size_t atoms) const {
		return (shieldings.empty() || shieldings.size() == atoms) &&
			   (couplings.empty() || couplings.size() == atoms * atoms) &&
			   (isotopes.empty() || isotopes.size() == atoms);
	}
};

} // namespace mmp

#endif
