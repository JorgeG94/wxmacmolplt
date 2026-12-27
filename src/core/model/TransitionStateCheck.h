/*
 * Whether a stationary point is the transition state between a reactant and a
 * product: how many imaginary modes it has, and whether following one leads
 * towards the reactant one way and the product the other. It looks at the
 * direction at the transition state only; that the paths end there takes an
 * intrinsic reaction coordinate.
 */

#ifndef MMP_TRANSITIONSTATECHECK_H
#define MMP_TRANSITIONSTATECHECK_H

#include "ReactionPath.h"

#include <vector>

class Frame;
class MoleculeData;
class WinPrefs;

namespace mmp {

/**
 * The imaginary modes of a frame that has any, the largest wavenumber first. Modes that
 * are translations or rotations, which GAMESS lists among the others, are left out
 * whatever their wavenumber.
 * @param prefs for the atomic masses.
 */
std::vector<long> ImaginaryModes(const ::Frame & frame, const WinPrefs & prefs);

/// What a mode does to a bond that the reaction changes.
struct ModeBond {
	BondChange change;
	double reactant, transition, product; ///< lengths, Angstrom
	/// How the length changes along the mode, for each Angstrom that the atom moving most
	/// goes: positive when it grows. The mode's direction is the one of ModeCheck::forward.
	double rate;
	bool moves; ///< the rate is more than what any vibration does to a bond
};

enum class ModeMatch {
	Connects, ///< one way leads to the reactant, the other to the product
	Partly,   ///< so it does, but not in all the reaction changes
	Unrelated ///< it is another motion
};

struct ModeCheck {
	ModeMatch match = ModeMatch::Unrelated;
	/// Whether the mode's vectors, as they are, point towards the product; otherwise their
	/// opposites do. Of no meaning when Unrelated.
	bool forward = true;
	/// By atom, those of BondChanges. Empty if no bond breaks or forms; then the check
	/// compares the mode with where the atoms go instead.
	std::vector<ModeBond> bonds;
	/// Without bonds that change: the cosine between the mode, in the direction of the
	/// product, and the way to the product and to the reactant; 0 otherwise.
	double toProduct = 0.0, toReactant = 0.0;
};

/**
 * Compares a mode of the transition state with the reaction.
 * @throws std::invalid_argument unless the three have the same atoms, CanStartPath holds for
 *         them and transition has vectors for the mode.
 */
ModeCheck CheckMode(const ::Frame & reactant, const ::Frame & product, const ::Frame & transition,
					long mode, const WinPrefs & prefs);

/**
 * Adds a copy of a structure from another molecule, its atoms, bonds and normal modes, as
 * the frame after the one given, laid on that one. Energies, orbitals and other results are
 * left behind. It becomes the current frame.
 * @param after index of a frame, from 0, that has the same atoms.
 * @return the new frame; data owns it.
 * @throws std::invalid_argument if there is no such frame. Nothing is changed then.
 */
const ::Frame * InsertStructure(MoleculeData & data, long after, const ::Frame & source);

} // namespace mmp

#endif
