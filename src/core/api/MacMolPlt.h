/*
 * The public C++ API of libmacmolplt: read a file, get its data as plain
 * values (vectors of numbers, strings), and calculate 3D grids. Used by the
 * Python bindings; the internal classes (MoleculeData, Frame, ...) stay
 * private to the library.
 *
 * Units: coordinates, grid origins and spacings in Angstrom; energies in
 * Hartree; vibrational frequencies in cm^-1.
 */

#ifndef MMP_API_H
#define MMP_API_H

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

class MoleculeData;

namespace mmp {

/// Reading or calculation failed; what() says why.
class Error : public std::runtime_error {
public:
	explicit Error(const std::string & what) : std::runtime_error(what) {}
};

/**
 * Loads the default preferences (atom radii, masses, bonding rules...) from
 * the app's MacMolPlt.Prefs.xml. The readers use them, so call this before
 * reading to get the same results as the app. Throws Error if the file can't
 * be read.
 */
void Initialize(const std::string & defaultPreferencesFile);

struct EnergyValue {
	int type;		///< TypeOfEnergy (RHF, DFT, MP2, CCSD(T), ...)
	double value;
};

struct Vibrations {
	/// As printed by the program; imaginary ones end in "i".
	std::vector<std::string> frequency_labels;
	/// Numeric frequencies; imaginary ones are negative.
	std::vector<double> frequencies;
	std::vector<std::string> symmetry;
	std::vector<double> intensities;
	std::vector<double> reduced_mass;
	std::vector<double> raman_intensity;
	std::vector<double> depolarization;
	/// Displacements, modes x atoms x 3.
	std::vector<double> normal_modes;
	long num_modes = 0;
};

struct OrbitalSet {
	std::string label;
	int wavefunction = 0;	///< TypeOfWavefunction
	int orbital_type = 0;	///< TypeOfOrbital
	long num_alpha = 0, num_beta = 0;
	long num_occupied_alpha = 0, num_occupied_beta = 0;
	long num_basis_functions = 0;
	std::vector<double> energies_alpha, energies_beta;
	std::vector<double> occupations_alpha, occupations_beta;
	std::vector<std::string> symmetry_alpha, symmetry_beta;
	/// MO coefficients, orbitals x basis functions.
	std::vector<double> coefficients_alpha, coefficients_beta;
};

struct Frame {
	double energy = 0.0;
	std::vector<EnergyValue> energies;
	double time = 0.0;
	long irc_point = 0;
	std::vector<int> atomic_numbers;
	/// Atoms x 3, Angstrom.
	std::vector<double> coordinates;
	/// Bonds x 2, 0-based atom indices.
	std::vector<long> bonds;
	std::vector<int> bond_orders;
	bool has_gradient = false;
	double gradient_rms = 0.0, gradient_max = 0.0;
	/// Atoms x 3; empty if only the RMS/max were read.
	std::vector<double> gradient;
	bool has_vibrations = false;
	Vibrations vibrations;
	std::vector<OrbitalSet> orbital_sets;
};

struct Shell {
	int type = 0;		///< ShellType: 0 = S, 1 = P, 2 = D, ... (L shells are SP)
	std::vector<double> exponents;
	std::vector<double> coefficients;	///< as read (unnormalised)
};

struct Basis {
	std::vector<Shell> shells;
	long num_functions = 0;			///< Cartesian
	long num_functions_spherical = 0;
	/// Per atom: first and last shell index (atoms x 2).
	std::vector<long> shell_ranges;
	std::vector<long> nuclear_charges;
};

/// Values on a regular 3D grid: values[(ix*ny + iy)*nz + iz].
struct Grid {
	long nx = 0, ny = 0, nz = 0;
	double origin[3] = {0, 0, 0};
	double spacing[3] = {0, 0, 0};
	double min = 0.0, max = 0.0;
	std::vector<double> values;
};

class Molecule {
public:
	/// Reads a file of any supported format. Throws Error on failure.
	static std::unique_ptr<Molecule> Read(const std::string & path);
	~Molecule();

	long NumFrames() const;
	/// Frame data, index 0-based.
	Frame GetFrame(long index) const;
	bool HasBasis() const;
	Basis GetBasis() const;

	/**
	 * Molecular orbital on a 3D grid around the molecule of the given frame.
	 * points (at least 10) sets the grid density: the box fits the molecule,
	 * so the number of points per side varies around it. beta selects the
	 * beta orbitals of a UHF set.
	 */
	Grid OrbitalGrid(long frame, long orbitalSet, long orbital, long points, bool beta = false);
	/// Total electron density, from the frame's occupied orbitals.
	Grid TotalDensityGrid(long frame, long points);
	/// Molecular electrostatic potential.
	Grid MEPGrid(long frame, long points);

private:
	Molecule();
	std::unique_ptr<MoleculeData> data;
};

}  // namespace mmp

#endif
