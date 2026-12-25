/*
 * Moves the atoms of a force field downhill until the forces are small: the
 * geometry behind a quick clean-up of a drawn structure.
 */

#ifndef MMP_ENERGYMINIMIZER_H
#define MMP_ENERGYMINIMIZER_H

#include <functional>
#include <vector>

namespace mmp {

class UniversalForceField;

struct MinimizerOptions {
	/// Converged when no component of the gradient is larger, kcal/mol/Angstrom.
	double gradientTolerance = 0.05;
	/// Of the whole minimization. Reaching it is an ordinary outcome, not an error.
	int maxSteps = 5000;
	/// Asked before every step; returning false ends the minimization. May be empty.
	/// @param step the steps taken so far, energy in kcal/mol.
	std::function<bool(int step, double energy)> proceed;
};

enum class MinimizerOutcome {
	Converged,
	StepLimit,
	Cancelled,
	Stalled ///< no step lowers the energy although the gradient is not small
};

struct Minimization {
	MinimizerOutcome outcome;
	std::vector<double> coordinates; ///< of the lowest energy found, whatever the outcome
	double startEnergy;              ///< kcal/mol
	double energy;                   ///< of coordinates, never above startEnergy
	int steps;
};

/**
 * Limited-memory BFGS. The energy falls at every step and no atom moves more
 * than 0.2 Angstrom in one, so that a poor structure relaxes to the minimum
 * next to it and is not thrown apart.
 *
 * A structure can be balanced without being a minimum, such as a methane
 * drawn flat or two atoms in the same place. So a converged structure is
 * shaken a little and relaxed again, and the result kept if it is lower. The
 * shaking is the same every time: equal input gives equal output.
 *
 * @param start x, y and z of each atom, Angstrom.
 * @throws std::invalid_argument if there are not three finite coordinates per
 *         atom of the force field, or the tolerance is not positive.
 */
Minimization MinimizeEnergy(const UniversalForceField & field, const std::vector<double> & start,
							const MinimizerOptions & options = {});

} // namespace mmp

#endif
