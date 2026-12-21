/*
 * Export writers (src/core/io/writers), byte for byte.
 *
 * Reads each input with the core reader, runs every writer of ExportWriters.h
 * on it and compares the text with tests/core/export_expected/<input>/<case>.
 * Those references were produced by the writers' old implementation, the
 * MolDisplayWin methods of the application, so this test also shows that
 * moving them to the core changed no byte. An empty reference means the
 * writer produces nothing (for example frequencies for a file without normal
 * modes).
 *
 * Also checks that writing every GAMESS frame leaves the current frame as
 * it was.
 *
 * Usage: core_export_writers_test <MacMolPlt.Prefs.xml> <source directory>
 */

#include "Globals.h"
#include "BFiles.h"
#include "ExportWriters.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"

#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

int gFailures = 0;

void Fail(const std::string & what) {
	std::printf("FAIL: %s\n", what.c_str());
	++gFailures;
}

/// Runs a writer into a temporary file and returns what it wrote.
std::string Capture(const std::function<void(BufferFile &)> & write) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(tmpfile(), fclose);
	if (!file) return std::string("<tmpfile failed>");
	{
		BufferFile buffer(file.get(), true);
		write(buffer);
	}
	fflush(file.get());
	const long size = ftell(file.get());
	if (size <= 0) return std::string();
	rewind(file.get());
	std::string text(static_cast<size_t>(size), '\0');
	if (fread(&text[0], 1, text.size(), file.get()) != text.size())
		return std::string("<read failed>");
	return text;
}

bool ReadFileText(const std::string & path, std::string & text) {
	std::ifstream in(path, std::ios::binary);
	if (!in) return false;
	text.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
	return true;
}

/// Line number and text of the first difference, for the failure message.
std::string FirstDifference(const std::string & expected, const std::string & actual) {
	std::istringstream a(expected), b(actual);
	std::string la, lb;
	for (int line = 1;; ++line) {
		const bool ga = static_cast<bool>(std::getline(a, la));
		const bool gb = static_cast<bool>(std::getline(b, lb));
		if (!ga && !gb) return "same lines, different line endings or trailing bytes";
		if (ga != gb || la != lb)
			return "line " + std::to_string(line) + ": expected '" + (ga ? la : "<end>") +
				   "' got '" + (gb ? lb : "<end>") + "'";
	}
}

struct Case {
	std::string source;	///< input path relative to the source directory
	std::string name;	///< directory under export_expected
};

class Run {
public:
	Run(const std::string & sourceDir, const Case & c) : dir(sourceDir), input(c) {}

	void Check(const std::string & name, const std::string & actual) {
		const std::string label = input.name + "/" + name;
		std::string expected;
		if (!ReadFileText(dir + "/tests/core/export_expected/" + label, expected)) {
			Fail(label + ": no reference file");
			return;
		}
		if (expected != actual)
			Fail(label + ": output differs from the reference, " + FirstDifference(expected, actual));
		else
			++passed;
	}

	int passed = 0;

private:
	std::string dir;
	Case input;
};

void RunInput(const std::string & sourceDir, const Case & c, const WinPrefs & defaultPrefs) {
	// Like a window of the application: the input is read with, and written
	// with, a private copy of the default preferences. The reader changes the
	// plot options of the preferences it is given (for example it adds the RMS
	// gradient column for an optimization), so inputs must not share them.
	WinPrefs prefs = defaultPrefs;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, &prefs, &progress);
	if (reader.ReadFile(sourceDir + "/" + c.source) <= 0) {
		Fail(c.source + ": cannot read the input");
		return;
	}
	// What the application does to a newly opened model (MolDisplayWin::ResetModel),
	// which sets the zoom the POV-Ray export reads.
	data.CenterModelWindow();
	data.SetMoleculeSize(1.25f * (data.GetMaxSize() + 1.0f));
	data.ResetRotation();
	Run run(sourceDir, c);
	const bool multiFrame = data.GetNumFrames() > 1;
	const bool modes = data.GetCurrentFramePtr()->GetFrequencies() != NULL;

	run.Check("gamess-current", Capture([&](BufferFile & b) {mmp::WriteGamessData(b, data, prefs, false);}));
	if (multiFrame)
		run.Check("gamess-all", Capture([&](BufferFile & b) {mmp::WriteGamessData(b, data, prefs, true);}));
	run.Check("energies-current", Capture([&](BufferFile & b) {mmp::WriteTabbedEnergies(b, data, prefs, false);}));
	if (multiFrame)
		run.Check("energies-all", Capture([&](BufferFile & b) {mmp::WriteTabbedEnergies(b, data, prefs, true);}));
	run.Check("frequencies", Capture([&](BufferFile & b) {mmp::WriteFrequencies(b, data);}));
	run.Check("xyz-current", Capture([&](BufferFile & b) {mmp::WriteXYZ(b, data, prefs, false, false, false);}));
	if (multiFrame)
		run.Check("xyz-all", Capture([&](BufferFile & b) {mmp::WriteXYZ(b, data, prefs, true, false, false);}));
	if (modes) {
		run.Check("xyz-modes", Capture([&](BufferFile & b) {mmp::WriteXYZ(b, data, prefs, false, true, false);}));
		run.Check("xyz-animate", Capture([&](BufferFile & b) {mmp::WriteXYZ(b, data, prefs, false, false, true);}));
		data.SetDrawMode(true);
		run.Check("xyz-current-drawmode",
				  Capture([&](BufferFile & b) {mmp::WriteXYZ(b, data, prefs, false, false, false);}));
		data.SetDrawMode(false);
	}
	run.Check("mdl", Capture([&](BufferFile & b) {mmp::WriteMDLMol(b, data, prefs);}));
	run.Check("vrml", Capture([&](BufferFile & b) {mmp::WriteVRML(b, data, prefs);}));
	run.Check("pov", Capture([&](BufferFile & b) {mmp::WritePOVRay(b, data, prefs);}));
	if (multiFrame) {
		data.SetCurrentFrame(2);
		run.Check("gamess-frame2", Capture([&](BufferFile & b) {mmp::WriteGamessData(b, data, prefs, false);}));
		run.Check("mdl-frame2", Capture([&](BufferFile & b) {mmp::WriteMDLMol(b, data, prefs);}));
		run.Check("xyz-frame2", Capture([&](BufferFile & b) {mmp::WriteXYZ(b, data, prefs, false, false, false);}));
		run.Check("gamess-all-from-frame2",
				  Capture([&](BufferFile & b) {mmp::WriteGamessData(b, data, prefs, true);}));
		if (data.GetCurrentFrame() != 2)
			Fail(c.name + ": writing all frames left frame " + std::to_string(data.GetCurrentFrame()) +
				 " current instead of 2");
	}
	std::printf("%s: %d outputs identical\n", c.name.c_str(), run.passed);
}

}	// namespace

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <source directory>\n", argv[0]);
		return 2;
	}
	if (!InitCorePreferences(argv[1])) {
		std::fprintf(stderr, "core_export_writers_test: unable to load preferences\n");
		return 2;
	}
	const std::string source = argv[2];
	const std::vector<Case> cases = {
		{"samples/water.log", "water.log"},
		{"tests/golden/inputs/ethanol.mol", "ethanol.mol"},
		{"tests/golden/inputs/ethanol_2frames.xyz", "ethanol_2frames.xyz"},
		{"tests/golden/inputs/gamess/exam01.log", "exam01.log"},
		{"tests/golden/inputs/gamess/exam10.log", "exam10.log"},
		{"tests/golden/inputs/gamess/exam17.log", "exam17.log"},
		{"tests/golden/inputs/gamess/exam18.log", "exam18.log"},
	};
	const WinPrefs defaultPrefs = *gPreferences;
	for (const Case & c : cases) RunInput(source, c, defaultPrefs);
	std::printf("%d failure(s)\n", gFailures);
	return gFailures == 0 ? 0 : 1;
}
