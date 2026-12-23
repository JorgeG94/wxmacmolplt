// core_dump <preferences> <input> <output>: reads <input> with the core only
// and writes the golden dump (see GoldenDump.h). tests/golden/run_goldens.py
// compares the dump with tests/golden/expected/. The app's --golden-dump
// produces the same bytes through MolDisplayWin::OpenFile.
#include "Globals.h"
#include "FileReader.h"
#include "GoldenDump.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "TestPrefs.h"

#include <cstdio>
#include <string>

int main(int argc, char ** argv) {
	if (argc != 4) {
		std::fprintf(stderr, "usage: %s <preferences> <input> <output>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "core_dump: unable to load preferences\n");
		return 2;
	}

	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	const long result = reader.ReadFile(std::string(argv[2]));

	FILE * out = std::fopen(argv[3], "w");
	if (!out) {
		std::fprintf(stderr, "core_dump: cannot write %s\n", argv[3]);
		return 3;
	}
	GoldenDump::Write(out, result, &data, gPreferences);
	std::fclose(out);
	return (result > 0) ? 0 : 2;
}
