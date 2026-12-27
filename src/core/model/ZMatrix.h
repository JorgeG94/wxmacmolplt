/*
 * Editing and building with a z-matrix: which atoms an atom is placed from, where a
 * new atom goes, and z-matrices as text. The z-matrix itself is MOPacInternals.
 */

#ifndef MMP_ZMATRIX_H
#define MMP_ZMATRIX_H

#include <array>
#include <memory>
#include <string>
#include <vector>

class Frame;
class MOPacInternals;
class MoleculeData;
class WinPrefs;

namespace mmp {

/// An atom's coordinates: its distance from the first reference atom, the angle with the
/// second and the dihedral with the third (Angstrom, degrees). Atoms count from 0.
struct ZMatrixEntry {
	std::array<long, 3> references = {-1, -1, -1}; ///< -1 for those it does not have
	std::array<double, 3> values = {0.0, 0.0, 0.0};
};

/// The number of reference atoms an atom has when atomsBefore atoms come before it.
long ReferenceCount(long atomsBefore);

/// The z-matrix of data, made if it has none, for the atoms and places of the current frame.
MOPacInternals & CurrentZMatrix(MoleculeData & data);

/**
 * Makes another atom, which must come before atom, its reference (0 bond, 1 angle,
 * 2 dihedral); if it already is one of the others, the two change places. The values
 * follow, and no atom moves.
 * @return false, with nothing changed, if atom has no such reference or reference does not
 *		come before it.
 */
bool SetZMatrixReference(MoleculeData & data, long atom, int part, long reference);

/**
 * Chooses every atom's reference atoms again: where possible the atom it is bonded to,
 * the one that atom is bonded to, and an atom that shares both, so that turning one atom
 * about a bond turns the rest of its group. No atom moves.
 */
void ChooseReferencesFromBonds(MoleculeData & data);

/// The atoms, ascending, whose three reference atoms lie in a line in frame, or nearly: a
/// dihedral says nothing about their place.
std::vector<long> AtomsWithoutDihedral(const MOPacInternals & zmatrix, const Frame & frame);

/// The last atom with fewer single bonds than its element usually has; the last atom if
/// there is none, -1 without atoms.
long AtomToAddTo(const Frame & frame);

/**
 * Coordinates for a new atom of this element, in a place that is free. It is bonded to
 * the first of the picked atoms, has its angle with the second and its dihedral with the
 * third; those not given are chosen, the first with AtomToAddTo. Picks that are not atoms of frame or repeat one
 * are left out.
 */
ZMatrixEntry SuggestAtom(const Frame & frame, int element, const std::vector<long> & picked);

/**
 * Adds an atom to the current frame, after the others, and its bond to the first
 * reference. Nothing else moves.
 * @throws std::invalid_argument unless the references are as many as ReferenceCount says and
 *		all different atoms of the frame.
 */
void AddZMatrixAtom(MoleculeData & data, int element, const ZMatrixEntry & entry);

/**
 * Reads a z-matrix as in a GAMESS (COORD=ZMT) or Gaussian input, with or without
 * variables after it, or the $DATA group around it.
 * @throws DataError if the text has none or a line of it cannot be read, naming the line.
 */
std::unique_ptr<MoleculeData> ReadZMatrixText(const std::string & text, WinPrefs & prefs);

/// Whether the current frame of data has no atoms, or the elements of source in the same order.
bool CanApplyZMatrix(const MoleculeData & data, const MoleculeData & source);

/**
 * Gives the current frame the places and reference atoms of source; a frame without atoms
 * also gets its atoms and bonds.
 * @return false, with nothing changed, unless CanApplyZMatrix.
 */
bool ApplyZMatrix(MoleculeData & data, const MoleculeData & source, WinPrefs & prefs);

} // namespace mmp

#endif
