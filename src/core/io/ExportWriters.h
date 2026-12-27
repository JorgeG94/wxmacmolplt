/*
 * ExportWriters.h
 *
 * Writers that export a molecule to text formats other programs read:
 * GAMESS $DATA, tabbed energies, frequencies, XYZ, MDL mol, VRML and POV-Ray.
 * Each writes to a BufferFile and reads only the molecule and the
 * preferences, so they run without a window. They were MolDisplayWin methods.
 *
 * Each writer flushes the BufferFile when done and throws FileError if the
 * file could not be written.
 *
 * The writers take the current frame (and, for XYZ, the draw mode) from the
 * molecule; a caller that wants another frame selects it first.
 */
#ifndef MMP_EXPORTWRITERS_H
#define MMP_EXPORTWRITERS_H

#include <string>

class BufferFile;
class Frame;
class MoleculeData;
class WinPrefs;

namespace mmp {

/// Writes the coordinates as the GAMESS $DATA (and $EFRAG) group. With
/// allFrames a series of $DATA groups, one per frame, is written for the
/// caller to divide as needed. Walking the frames changes the current frame
/// of data temporarily; it is restored (and the internal coordinates are
/// brought back in line with it) before the function returns.
void WriteGamessData(BufferFile & out, MoleculeData & data, WinPrefs & prefs, bool allFrames);

/// Writes the plotted energies (and the gradient, bond length and angle
/// columns the plot options select) as a tab delimited table: the current
/// frame, or all frames. data and prefs are not const because the bond
/// length and angle getters of Frame and the plot options of WinPrefs are not.
void WriteTabbedEnergies(BufferFile & out, MoleculeData & data, WinPrefs & prefs, bool allFrames);

/// Writes the frequencies, intensities and, if present, Raman intensities of
/// the current frame as a tab delimited table. Writes nothing when the frame
/// has no normal modes.
void WriteFrequencies(BufferFile & out, const MoleculeData & data);

/// Writes XYZ files. allFrames: one geometry per frame (otherwise only the
/// current frame); allModes: one geometry per normal mode of the current
/// frame, with the mode vectors appended; animateMode: 20 geometries that
/// move along the current normal mode. animateMode wins over allModes,
/// which wins over allFrames. Both mode variants write nothing when the
/// frame has no normal modes. Otherwise the current mode's vectors are
/// appended to each atom when the draw mode of data shows them.
void WriteXYZ(BufferFile & out, const MoleculeData & data, const WinPrefs & prefs,
			  bool allFrames, bool allModes, bool animateMode);

/// The atoms of one frame as XYZ text, as put on the clipboard: the number of
/// atoms, a blank comment line, then an element symbol and the coordinates in
/// Angstroms per atom. selectedOnly leaves out (and does not count) the atoms
/// that are not selected, unless no atom is selected.
std::string XYZText(const Frame & frame, bool selectedOnly);

/// Writes the current frame as an MDL mol file (V2000).
void WriteMDLMol(BufferFile & out, const MoleculeData & data, const WinPrefs & prefs);

/// Writes the current frame as VRML 2.0: a sphere per visible atom and two
/// cylinders (one per end colour) per bond.
void WriteVRML(BufferFile & out, const MoleculeData & data, const WinPrefs & prefs);

/// Writes the model as POV-Ray input (atoms, bonds, labels, surfaces).
void WritePOVRay(BufferFile & out, MoleculeData & data, WinPrefs & prefs);

}	// namespace mmp

#endif
