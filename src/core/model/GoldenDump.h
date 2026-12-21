/*
 * GoldenDump: writes everything parsed from a file to a plain-text dump, so
 * parser and orbital/grid results can be compared against stored "golden"
 * references (see tests/golden). Two headless programs run this: the core
 * only `core_dump <prefs> <input> <output>` (what the golden/ tests use) and
 * the app's `wxMacMolPlt --golden-dump <input> <output>` (the golden-app/
 * cross-check). It lives in the core, with no wx or GL, so both can share it.
 *
 * The format is line oriented: "key: values..." with numbers printed at full
 * precision. tests/golden/compare.py compares dumps with numeric tolerances.
 * Bump kGoldenDumpVersion when the format changes and regenerate references.
 */

#ifndef GOLDENDUMP_H
#define GOLDENDUMP_H

#include <cstdio>

class MoleculeData;
class Surf3DBase;
class WinPrefs;

const int kGoldenDumpVersion = 1;

class GoldenDump {
public:
	/// Dumps all frames, the basis set, orbital/density grids for the current
	/// frame and the GAMESS input deck regenerated from the parsed options.
	/// openResult is the value the reader returned; data and prefs may be null
	/// when it is not positive. Neither is owned.
	static void Write(FILE * out, long openResult, MoleculeData * data, WinPrefs * prefs);

private:
	static void DumpGrids(FILE * out, MoleculeData * data, WinPrefs * prefs);
	static void DumpGrid(FILE * out, const char * name, Surf3DBase * surf);
	static void DumpGAMESSInput(FILE * out, MoleculeData * data, WinPrefs * prefs);
};

#endif
