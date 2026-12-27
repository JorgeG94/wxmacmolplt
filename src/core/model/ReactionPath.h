/*
 * A path from a reactant to a product, whose middle is a first guess at the
 * transition state: which bonds the reaction changes, which atom of a product
 * from another file is which of the reactant, and the structures between.
 */

#ifndef MMP_REACTIONPATH_H
#define MMP_REACTIONPATH_H

#include "MyTypes.h"

#include <optional>
#include <vector>

class Frame;
class MoleculeData;
class WinPrefs;

namespace mmp {

/// Whether both have the same elements in the same order, which a path needs.
bool SameAtoms(const ::Frame & a, const ::Frame & b);

/// Whether the frame has atoms, and none that are effective fragments, which are rigid,
/// or SIMOMM atoms.
bool CanStartPath(const ::Frame & frame);

/// A bond only one of the two structures has; the lower atom first, from 0.
struct BondChange {
	long atom1;
	long atom2;
	bool forms; ///< the product has it; otherwise the reactant
};

/**
 * The bonds that break and form, by atom. Changes of the bond order are left out, and
 * hydrogen bonds do not count as bonds.
 * @pre SameAtoms
 */
std::vector<BondChange> BondChanges(const ::Frame & reactant, const ::Frame & product);

/**
 * Which atom of the product is which of the reactant: entry i is the product's atom that
 * is atom i of the reactant. The order the product has is kept unless it does not fit or
 * another one found changes fewer bonds. The search is a heuristic: it finds the
 * order a chemist would give for a few bonds changed, but does not prove it the best.
 * @return nullopt if the two do not have the same number of atoms of each element.
 */
std::optional<std::vector<long>> MatchAtoms(const ::Frame & reactant, const ::Frame & product);

/**
 * Puts the atoms of a structure in another order: atom order[i] becomes atom i. Its bonds
 * follow and its fragments are dropped.
 * @pre the frame has no results that go by atom (CanCleanUpGeometry's list).
 * @throws std::invalid_argument if order is not a permutation of the frame's atoms.
 */
void ReorderAtoms(::Frame & frame, const std::vector<long> & order);

/**
 * The rotation and shift (as Rotate3DPt takes them) that bring the points closest to
 * target, in the least squares sense. Never a reflection.
 * @throws std::invalid_argument unless there are as many points as targets, and any.
 */
void Superposition(const std::vector<CPoint3D> & points, const std::vector<CPoint3D> & target,
				   Matrix4D transform);

enum class PathKind {
	/// Every distance between two atoms goes evenly from its value in the reactant to that in
	/// the product, as nearly as they allow together: the image dependent pair potential of
	/// Smidstrup et al., J. Chem. Phys. 140, 214106 (2014). Atoms do not run into each other.
	Distances,
	StraightLine ///< every atom goes straight, evenly
};

/**
 * The structures between start and end, points of them, without the two ends. Each is x, y
 * and z of every atom, as start and end are, Angstrom.
 * @throws std::invalid_argument unless start and end have the same size, a multiple of
 *         three, and points is positive.
 */
std::vector<std::vector<double>> InterpolatePath(const std::vector<double> & start,
												 const std::vector<double> & end, long points,
												 PathKind kind);

/**
 * Turns the product onto the reactant and adds the frames of the path between them. The
 * bonds of the new frames are found from their distances if the preferences ask for
 * that; otherwise they are those both ends have.
 * @param reactant the index of the reactant, from 0. The product is the next frame.
 * @return the new frames, in order; data owns them. The middle one is the current frame.
 * @throws std::invalid_argument unless both frames exist, SameAtoms and CanStartPath hold
 *         and points is positive. Nothing is changed then.
 */
std::vector<const ::Frame *> InsertPath(MoleculeData & data, long reactant, long points,
										PathKind kind, WinPrefs & prefs);

} // namespace mmp

#endif
