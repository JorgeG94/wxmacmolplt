/*
 * What the metalquicha, terco and GAMESS results readers share. A file and its companions are
 * parsed and checked completely into a Document before FileReader touches the
 * molecule data, so a file that is refused leaves nothing behind. Parse
 * functions report what is wrong by throwing Error.
 */

#ifndef PROGRAMDATA_H
#define PROGRAMDATA_H

#include "CoreError.h"
#include "BFiles.h"
#include "Fragmentation.h"
#include "MyTypes.h"
#include "SpectrumData.h"

#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

class WinPrefs;

namespace mmp::program {

/// The message is shown to the user.
struct Error : mmp::Error {
	using mmp::Error::Error;
};

struct Geometry {
	std::vector<int> elements;       ///< atomic numbers
	std::vector<double> coordinates; ///< 3 per atom, Angstrom

	std::size_t Atoms() const { return elements.size(); }
};

/// A bond the file lists, atoms counted from 0.
struct ListedBond {
	long first;
	long second;
	BondOrder order;
};

/// Normal modes ready to be stored in a VibRec.
struct Vibrations {
	std::vector<std::string> frequencies; ///< cm^-1, imaginary ones end in "i"
	std::vector<double> modes;            ///< mass-weighted, atom + mode * atoms, 3 each
	std::vector<std::string> symmetries;  ///< this and the rest may be empty
	std::vector<double> reducedMasses;    ///< amu
	std::vector<double> irIntensities;    ///< Debye^2/amu-Angstrom^2, as GAMESS
	std::vector<double> ramanActivities;  ///< Angstrom^4/amu
	std::vector<double> depolarizations;
};

/// The orbitals of one spin, or all of a set that does not tell the spins apart.
struct SpinOrbitals {
	std::size_t count = 0;
	std::vector<double> coefficients; ///< count vectors over the functions of the BasisRecord
	std::vector<double> energies;     ///< hartree; this and the rest may be empty
	std::vector<double> occupations;  ///< empty when occupied says it all
	std::vector<std::string> symmetries;
	long occupied = 0; ///< the orbitals from the first that hold electrons
};

struct OrbitalSetRecord {
	TypeOfWavefunction wavefunction = TypeOfWavefunction::unknownWavefunction;
	TypeOfOrbital type = TypeOfOrbital::unknownOrbitalType;
	SpinOrbitals alpha;
	/// Without orbitals unless the set has separate ones. For ROHF, occupied counts the
	/// doubly occupied orbitals of alpha.
	SpinOrbitals beta;
};

/// A shell of Cartesian functions, each normalized to 1.
struct ShellRecord {
	long atom = 0; ///< from 0
	int l = 0;     ///< angular momentum, at most 6; 1 for an sp shell
	bool sp = false;
	std::vector<double> exponents;
	std::vector<double> coefficients;  ///< of normalized primitives; the s ones of an sp shell
	std::vector<double> pCoefficients; ///< of an sp shell
};

/// The functions of a shell are in the order of BasisShell::GetLabel.
struct BasisRecord {
	std::vector<ShellRecord> shells;  ///< by atom, the first atom's first
	std::vector<long> nuclearCharges; ///< one per atom, without the cores of core potentials
};

/// What the run was, in GAMESS's words; empty where the file does not say or it is NONE.
struct RunOptions {
	std::string title;
	std::string runType;
	std::string scfType;
	std::string functional;
	std::string ciType;
	std::string ccType;
	long mpLevel = 0;
};

struct FrameRecord {
	Geometry geometry;
	/// The effective fragment, from 1, of each of the last atoms of geometry; empty when
	/// the run had none.
	std::vector<long> effectiveFragments;
	std::vector<ListedBond> bonds;
	Fragmentation fragments;      ///< empty, or fitting geometry's atoms
	std::optional<double> energy; ///< hartree
	std::vector<std::pair<TypeOfEnergy, double>> typedEnergies;
	std::vector<double> gradient; ///< empty or 3 per atom, hartree/bohr
	std::optional<double> gradientRms; ///< as the file gives it; else derived from gradient
	std::optional<double> gradientMaximum;
	std::optional<Vibrations> vibrations;
	SpectrumData spectra; ///< per-atom lists for geometry's atoms
	std::vector<OrbitalSetRecord> orbitals; ///< over the functions of the Document's basis
};

struct Document {
	std::vector<FrameRecord> frames;
	long charge = 0;
	long multiplicity = 1;
	std::vector<std::string> effectiveFragmentNames; ///< one per effective fragment
	std::optional<BasisRecord> basis; ///< on the atoms before those of effective fragments
	std::optional<RunOptions> run;
};

/// The frequency data of a file; the optional lists are empty or as long as
/// wavenumbers.
struct FileFrequencies {
	std::vector<double> wavenumbers; ///< cm^-1, imaginary ones negative
	std::vector<double> reducedMasses;
	std::vector<double> irKmPerMol;
	std::vector<double> ramanActivities;
	std::vector<double> depolarizations;
};

/**
 * The file's frequencies with mode vectors computed from its Hessian. The
 * list may hold the vibrations only (3N-6, 3N-5) or all 3N with the
 * translations and rotations near zero. Empty, with a logged reason, when the
 * two cannot be matched mode by mode.
 *
 * @param hessian 3N x 3N, hartree/bohr^2.
 */
std::optional<Vibrations> MatchVibrations(const Geometry & geometry,
										  const std::vector<double> & hessian,
										  const FileFrequencies & file, const WinPrefs & prefs);

/// The atomic number of an element symbol (any case) or number; 0 if unknown.
int ElementNumber(const std::string & symbol);

struct XyzFrame {
	Geometry geometry;
	std::string comment;
};
/// All frames of an xyz file. @param name the file, for messages.
std::vector<XyzFrame> ParseXyz(const std::string & text, const std::string & name);

/// The directory part of a path including its separator, empty for a bare name.
std::string DirectoryOf(const std::string & path);
std::string FileNameOf(const std::string & path);
bool IsAbsolutePath(const std::string & path);
/// relative seen from directory (as returned by DirectoryOf); absolute paths pass through.
std::string ResolvePath(const std::string & directory, const std::string & relative);
/// False when the file cannot be read.
bool ReadTextFile(const std::string & path, std::string & content);
std::string Lowercase(std::string text);

/**
 * Parses a metalquicha input deck, output or optimization record.
 * @param sourcePath where text came from, to find companion files; may be empty.
 */
Document ReadMqc(const std::string & text, TextFileType type, const std::string & sourcePath,
				 const WinPrefs & prefs);

/**
 * Parses a terco TOML input or --json result.
 * @param sourcePath where text came from, to find companion files; may be empty.
 */
Document ReadTerco(const std::string & text, TextFileType type, const std::string & sourcePath,
				   const WinPrefs & prefs);

/// Parses the JSON results file of GAMESS, which needs no other file.
Document ReadGamessResults(const std::string & text, const WinPrefs & prefs);

} // namespace mmp::program

#endif
