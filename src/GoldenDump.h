/*
 * GoldenDump: writes everything parsed from a file to a plain-text dump, so
 * parser and orbital/grid results can be compared against stored "golden"
 * references (see tests/golden). The app runs this headless with
 *     wxMacMolPlt --golden-dump <input> <output>
 *
 * The format is line oriented: "key: values..." with numbers printed at full
 * precision. tests/golden/compare.py compares dumps with numeric tolerances.
 * Bump kGoldenDumpVersion when the format changes and regenerate references.
 */

#ifndef GOLDENDUMP_H
#define GOLDENDUMP_H

#include <cstdio>

class MoleculeData;
class MolDisplayWin;
class Surf3DBase;
class WinPrefs;

const int kGoldenDumpVersion = 1;

class GoldenDump {
public:
	/// Dumps all frames, the basis set, orbital/density grids for the current
	/// frame and the GAMESS input deck regenerated from the parsed options.
	/// openResult is the value OpenFile returned.
	static void Write(FILE * out, long openResult, MolDisplayWin * win);

private:
	static void DumpGrids(FILE * out, MoleculeData * data, WinPrefs * prefs);
	static void DumpGrid(FILE * out, const char * name, Surf3DBase * surf);
	static void DumpGAMESSInput(FILE * out, MolDisplayWin * win);
};

#endif
