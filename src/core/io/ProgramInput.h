/*
 * Input files for metalquicha (JSON) and terco (TOML and an xyz file) from a
 * molecule and a set of options, and what the program would refuse of them.
 * Pure functions; nothing is read from or written to disk.
 *
 * Call CheckProgramInput first and show its sentences; write only when none of
 * them blocks.
 */
#ifndef MMP_PROGRAMINPUT_H
#define MMP_PROGRAMINPUT_H

#include "Fragmentation.h"

#include <optional>
#include <string>
#include <vector>

class Frame;

namespace mmp {

enum class InputProgram { Metalquicha, Terco };
enum class InputTask { Energy, Gradient, Optimize, Frequencies, OptimizeAndFrequencies };
enum class InputMethod {
	HartreeFock,
	Dft,
	Mp2,
	RiMp2,
	Ccsd,
	RiCcsd,
	CcsdT,
	RiCcsdT,
	Gfn1Xtb,
	Gfn2Xtb
};
enum class InputSolvation { None, Cpcm, Iefpcm };
enum class ExcitedStateMethod { Tda, Rpa };
enum class ExcitedStateSpin { Singlet, Triplet, Both };
/// A way of dividing the electrons among the atoms.
enum class PopulationScheme { Mulliken, Lowdin, Chelpg, Hirshfeld, Mbis };
enum class BondOrderScheme { Mayer, WibergLowdin };
/// What the intrinsic bond orbitals are localised by.
enum class IntrinsicLocalization { FourthPower, PipekMezey };
/// Where the second derivatives of a frequency calculation come from.
enum class HessianMethod { Analytical, Numerical };

/*
 * What DL-FIND, the optimizer of both programs, can be told. The first of each
 * is what both programs do by default.
 */
enum class OptimizationTarget { Minimum, TransitionState };
/// How a minimum is searched for. The last two are global searches.
enum class Minimizer {
	Lbfgs,
	ConjugateGradient,     ///< Polak-Ribiere, restarted every ten steps
	ConjugateGradientAuto, ///< restarted by the Powell-Beale test
	SteepestDescent,
	NewtonRaphson,
	DampedDynamics,
	Stochastic,
	Genetic
};
/// How a transition state is searched for.
enum class SaddleMethod { Prfo, Dimer };
enum class OptimizationCoordinates {
	Cartesian,
	Hdlc,   ///< delocalised internal ones in each molecule, Cartesian between
	HdlcTc, ///< Hdlc from all atom pairs (total connection), not the bonds
	Dlc,    ///< delocalised internal ones of one connected molecule
	DlcTc
};
/// How a search that holds a Hessian carries it from step to step.
enum class HessianUpdate { ProgramDefault, Bofill, Powell, Bfgs, None };
/// Who makes the first Hessian of such a search (terco).
enum class InitialHessian { Program, DlFind };
/// Which steps are accepted (terco).
enum class LineSearch { Automatic, EnergyTrust, GradientTrust, Scaling };

/// How metalquicha puts the energy together from fragments: a many-body
/// expansion (generalized when the fragments overlap), or the fragment
/// molecular orbital method.
enum class FragmentExpansion { ManyBody, Fmo };

/// Everything a user can choose. Options that do not apply to the program,
/// method or task are ignored, neither checked nor written.
struct ProgramInput {
	struct Scf {
		bool densityFitted = false;
		std::string fittingBasis = "def2-universal-jkfit";
		std::optional<long> maxIterations;     ///< unset: the program's default
		std::optional<double> energyTolerance; ///< hartree
	};
	struct Correlation {
		std::string fittingBasis = "cc-pvdz-rifit"; ///< of the RI methods
		bool frozenCore = true;
	};
	struct Solvation {
		InputSolvation model = InputSolvation::None;
		double dielectric = 78.3553;
	};
	struct Optimization {
		std::optional<long> maxSteps;
		std::optional<double> gradientTolerance; ///< hartree/bohr
		OptimizationTarget target = OptimizationTarget::Minimum;
		Minimizer minimizer = Minimizer::Lbfgs;         ///< of a minimum
		SaddleMethod saddleMethod = SaddleMethod::Prfo; ///< of a transition state
		OptimizationCoordinates coordinates = OptimizationCoordinates::Cartesian;
		/// Of a search that holds a Hessian, see HoldsHessian.
		HessianUpdate hessianUpdate = HessianUpdate::ProgramDefault;

		// The ones below are terco's alone.
		InitialHessian initialHessian = InitialHessian::Program; ///< see HoldsHessian
		LineSearch lineSearch = LineSearch::Automatic;           ///< see HasLineSearch
	};
	/// Of a frequency calculation. metalquicha has no symmetry number.
	struct Thermochemistry {
		double temperature = 298.15; ///< K
		double pressure = 1.0;       ///< atm
		long symmetryNumber = 1;
	};
	struct ExcitedStates {
		bool enabled = false;
		long count = 3;
		ExcitedStateMethod method = ExcitedStateMethod::Tda;
		ExcitedStateSpin spin = ExcitedStateSpin::Singlet;
		long target = 1; ///< the state terco's gradient and optimization follow, from 1
	};
	struct Properties {
		bool nmrShielding = false;
		bool spinSpinCoupling = false;
		bool polarizability = false;
		bool raman = false;

		// The ones below are metalquicha's alone.
		bool fukui = false;
		PopulationScheme fukuiPopulation = PopulationScheme::Hirshfeld; ///< not Lowdin, not MBIS
		bool charges = false;
		PopulationScheme chargeScheme = PopulationScheme::Mulliken;
		bool bondOrders = false;
		BondOrderScheme bondOrderScheme = BondOrderScheme::Mayer;
		bool naturalOrbitals = false;
		bool intrinsicOrbitals = false;
		IntrinsicLocalization intrinsicLocalization = IntrinsicLocalization::FourthPower;
		/// Charges, bond orders and the bonding analysis from the relaxed MP2
		/// density. Ignored unless RelaxedDensityApplies.
		bool relaxedDensity = false;
		bool bondingAnalysis = false; ///< quasi-atomic orbitals (GAMESS's QUAO)
		/// Of the bonding analysis.
		bool bondingEnergy = false; ///< resolve the energy into atoms and bonds
		bool bondingMolden = false; ///< write the orbitals to a Molden file
		bool bondingCube = false;   ///< write the occupied orbitals to a cube file
	};

	/// metalquicha's alone. Applies when the geometry has fragments.
	struct Fragments {
		bool enabled = false;
		FragmentExpansion expansion = FragmentExpansion::ManyBody;
		long level = 2; ///< fragments computed together at most
	};

	InputProgram program = InputProgram::Metalquicha;
	InputTask task = InputTask::Energy;
	InputMethod method = InputMethod::HartreeFock;
	std::string title;
	std::string functional = "b3lyp"; ///< of InputMethod::Dft
	std::string basis = "def2-svp";
	bool cartesianBasis = false;
	long charge = 0;
	long multiplicity = 1;
	Scf scf;
	Correlation correlation;
	Solvation solvation;
	Optimization optimization;
	/// Of a frequency calculation. Where the program has no analytical Hessian,
	/// Analytical gives the numerical one and CheckProgramInput remarks on it.
	HessianMethod hessianMethod = HessianMethod::Analytical;
	Thermochemistry thermochemistry;
	ExcitedStates excitedStates;
	Properties properties;
	Fragments fragments;
};

struct InputGeometry {
	std::vector<int> elements;       ///< atomic numbers
	std::vector<double> coordinates; ///< 3 per atom, Angstrom
	Fragmentation fragments = {};    ///< of these atoms; empty for none

	std::size_t Atoms() const { return elements.size(); }
};

/**
 * The quantum mechanical atoms of a frame and its fragments of them: effective
 * fragment and SIMOMM (MM) atoms are left out. The frame holds floats; each coordinate is the shortest
 * decimal that gives the same float back.
 */
InputGeometry InputGeometryOf(const Frame & frame);

/// Whether there is a relaxed density to ask for: RI-MP2, with charges, bond
/// orders or the bonding analysis.
bool RelaxedDensityApplies(const ProgramInput & input);

/// Whether the search uses second derivatives: Newton-Raphson and P-RFO.
bool HoldsHessian(const ProgramInput::Optimization & optimization);
/// Whether the search is a descent that accepts or rejects steps: steepest
/// descent, the conjugate gradients and L-BFGS, for a minimum.
bool HasLineSearch(const ProgramInput::Optimization & optimization);

/// Whether the program has the task, method, algorithm or update at all.
bool Offers(InputProgram program, InputTask task);
bool Offers(InputProgram program, InputMethod method);
bool Offers(InputProgram program, Minimizer minimizer);
bool Offers(InputProgram program, HessianUpdate update);

/*
 * Names to offer, the usual ones first; a user may type any other. The basis
 * lists are sets the program ships.
 */
const std::vector<std::string> & OfferedFunctionals(InputProgram program);
const std::vector<std::string> & OfferedBases(InputProgram program);
/// Fitting sets for ProgramInput::Correlation (RI).
const std::vector<std::string> & OfferedCorrelationFittingBases(InputProgram program);
/// Fitting sets for ProgramInput::Scf (J and K).
const std::vector<std::string> & OfferedScfFittingBases(InputProgram program);

struct InputIssue {
	bool blocks;      ///< the program would refuse or crash; otherwise a remark
	std::string text; ///< says what to change
};

/// Every problem with the input, blocking or not.
std::vector<InputIssue> CheckProgramInput(const ProgramInput & input,
										  const InputGeometry & geometry);

struct InputFile {
	std::string name;
	std::string text;
};

/**
 * The files of the calculation: stem.json for metalquicha; stem.toml and
 * stem.xyz for terco.
 *
 * @pre CheckProgramInput gives no blocking issue. The files are syntactically
 *      valid even when it does.
 * @param stem file name without directory or extension.
 */
std::vector<InputFile> WriteProgramInput(const ProgramInput & input, const InputGeometry & geometry,
										 const std::string & stem);

} // namespace mmp

#endif
