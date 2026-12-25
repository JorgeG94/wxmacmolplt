/*
 * The quick clean-up of a drawn structure: the Universal Force Field and the
 * energy minimizer applied to a frame.
 */

#ifndef MMP_GEOMETRYCLEANUP_H
#define MMP_GEOMETRYCLEANUP_H

#include "EnergyMinimizer.h"

#include <vector>

class Frame;

namespace mmp {

/**
 * Whether the frame can be cleaned up. Not when it has orbitals, normal modes,
 * surfaces, a gradient, excited states or NMR data, which belong to the
 * geometry they were computed for; not with effective fragments, which are
 * rigid, or SIMOMM atoms, whose bonds to the others are not known; and not with
 * fewer than two atoms.
 */
bool CanCleanUpGeometry(const ::Frame & frame);

/**
 * The frame, whose coordinates must be in Angstrom, is only read, so that the
 * caller can drop the result or save the old structure first.
 *
 * @pre CanCleanUpGeometry
 * @throws mmp::Error as PerceiveUffTopology.
 */
Minimization CleanUpGeometry(const ::Frame & frame, const MinimizerOptions & options = {});

/// Moves the atoms and changes nothing else.
/// @throws std::invalid_argument if there are not three coordinates per atom.
void SetCoordinates(::Frame & frame, const std::vector<double> & coordinates);

} // namespace mmp

#endif
