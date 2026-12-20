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
#include <optional>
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

// The kinds of energies, wavefunctions and orbitals the readers recognise.
// Same values as the internal TypeOfEnergy, TypeOfWavefunction and
// TypeOfOrbital (checked in MacMolPlt.cpp).
/// CCSD_T is CCSD(T); PT2/PT4 are MP2/MP4.
enum class EnergyType : int {
	Plain = 0,
	RHF = 1,
	UHF = 2,
	ROHF = 3,
	DFT = 4,
	PT2 = 5,
	PT4 = 6,
	GVB = 7,
	MCSCF = 8,
	MRMP2 = 9,
	CCSD = 10,
	CCSD_T = 11,
	CI = 12,
	G3MP2 = 13,
	Kinetic = 14,
	TranslationalKE = 15,
	RotationalKE = 16,
	Potential = 17
};

/// The wavefunction an orbital set comes from.
enum class WavefunctionType : int {
	Unknown = 0,
	RHF = 1,
	UHF = 2,
	ROHF = 3,
	GVB = 4,
	MCSCF = 5,
	CI = 6,
	RHFMP2 = 7,
	TDDFT = 8,
	EOM_CC = 9
};

/// What kind of orbitals a set holds.
enum class OrbitalType : int {
	Unknown = 0,
	Optimized = 1,
	Natural = 2,
	Localized = 3,
	RuedenbergLocalized = 4,
	BoysLocalized = 5,
	OrientedLocalized = 6,
	Guess = 7,
	DiabaticMolecular = 8,
	NonOrthogonalSVDLocalized = 9,
	PPASVDLocalized = 10,
	SVDExternalLocalized = 11,
	SplitQAExternalLocalized = 12,
	OrderedExternalLocalized = 13,
	VB2000VB = 14,
	VB2000Initial = 15,
	VB2000LocalizedMolecular = 16,
	VB2000Molecular = 17
};

struct EnergyValue {
	EnergyType type;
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
	WavefunctionType wavefunction = WavefunctionType::Unknown;
	OrbitalType orbital_type = OrbitalType::Unknown;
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
	/// Unset when neither the file nor the vectors give the value.
	std::optional<double> gradient_rms, gradient_max;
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
