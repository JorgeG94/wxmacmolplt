/*
 * What the core asks of whoever displays and edits a molecule (in the app,
 * the MolDisplayWin window). Keeps the core independent of the UI.
 */

#ifndef MMP_MOLECULE_OWNER_H
#define MMP_MOLECULE_OWNER_H

class MoleculeOwner {
public:
	virtual ~MoleculeOwner(void) {}
	/// True while the user edits only symmetry unique atoms; dependent atoms
	/// can't be selected then.
	virtual bool InSymmetryEditMode(void) = 0;
};

#endif
