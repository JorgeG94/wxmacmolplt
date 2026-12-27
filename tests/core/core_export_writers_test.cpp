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
 * Also checks that writing every GAMESS frame writes each frame once, in
 * order, and leaves the current frame as it was.
 *
 * Also checks the XYZ text that Copy puts on the clipboard: its exact form,
 * a selection of atoms, and that the XYZ reader reads it back.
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
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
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

/// A line split into whitespace gaps and tokens: gap0 tok0 gap1 tok1 ... gapN.
void SplitLine(const std::string & line, std::vector<std::string> & gaps, std::vector<std::string> & tokens) {
	gaps.clear();
	tokens.clear();
	size_t i = 0;
	for (;;) {
		const size_t gapEnd = line.find_first_not_of(" \t\r\n", i);
		if (gapEnd == std::string::npos) {
			gaps.push_back(line.substr(i));
			return;
		}
		gaps.push_back(line.substr(i, gapEnd - i));
		const size_t tokEnd = line.find_first_of(" \t\r\n", gapEnd);
		const size_t end = (tokEnd == std::string::npos) ? line.size() : tokEnd;
		tokens.push_back(line.substr(gapEnd, end - gapEnd));
		i = end;
	}
}

bool ParseNumber(const std::string & token, double & value) {
	if (token.empty()) return false;
	char * end = NULL;
	value = std::strtod(token.c_str(), &end);
	return end == token.c_str() + token.size();
}

/// Tokens match when identical, or when both are numbers that differ by no
/// more than half a unit in the last printed decimal place of the reference
/// (plus a tiny epsilon). That accepts floating point noise below the printed
/// precision (-0.0000 against 0.0000, as fused multiply-add on arm64 gives)
/// but not a changed digit.
bool TokensMatch(const std::string & expected, const std::string & actual) {
	if (expected == actual) return true;
	double e, a;
	if (!ParseNumber(expected, e) || !ParseNumber(actual, a)) return false;
	if (expected.find_first_of("eE") != std::string::npos) return false;	// no printed decimals to reason about
	int decimals = 0;
	const size_t dot = expected.find('.');
	if (dot != std::string::npos) decimals = static_cast<int>(expected.size() - dot - 1);
	return std::fabs(e - a) <= 0.5 * std::pow(10.0, -decimals) + 1e-9;
}

/// Same whitespace between the tokens, and every token matching.
bool LinesMatch(const std::string & expected, const std::string & actual) {
	if (expected == actual) return true;
	std::vector<std::string> ga, gb, ta, tb;
	SplitLine(expected, ga, ta);
	SplitLine(actual, gb, tb);
	if (ga != gb || ta.size() != tb.size()) return false;
	for (size_t i = 0; i < ta.size(); ++i)
		if (!TokensMatch(ta[i], tb[i])) return false;
	return true;
}

/// Line number and text of the first difference, or an empty string when the
/// texts match line by line (numbers within their printed precision).
std::string FirstDifference(const std::string & expected, const std::string & actual) {
	std::istringstream a(expected), b(actual);
	std::string la, lb;
	for (int line = 1;; ++line) {
		const bool ga = static_cast<bool>(std::getline(a, la));
		const bool gb = static_cast<bool>(std::getline(b, lb));
		if (!ga && !gb) break;
		if (ga != gb || !LinesMatch(la, lb))
			return "line " + std::to_string(line) + ": expected '" + (ga ? la : "<end>") +
				   "' got '" + (gb ? lb : "<end>") + "'";
	}
	if (!expected.empty() && !actual.empty() && (expected.back() == '\n') != (actual.back() == '\n'))
		return "different final line ending";
	return std::string();
}

void SelfCheck() {
	auto expect = [](bool ok, const char * what) {
		if (!ok) Fail(std::string("comparison self-check: ") + what);
	};
	expect(FirstDifference("O 0.0000 1.5\n", "O -0.0000 1.5\n").empty(), "-0.0000 must equal 0.0000");
	expect(!FirstDifference("O 0.0372\n", "O 0.0373\n").empty(), "0.0372 must differ from 0.0373");
	expect(!FirstDifference("O 0.0372\n", "O  0.0372\n").empty(), "a changed separator must differ");
	expect(!FirstDifference("O 0.0372\n", "O 0.0372 \n").empty(), "trailing space must differ");
	expect(!FirstDifference("O 0.0372\n", "N 0.0372\n").empty(), "a changed label must differ");
	expect(!FirstDifference("a\nb\n", "a\n").empty(), "a missing line must differ");
	expect(FirstDifference("3 4\n", "3 4\n").empty(), "identical text must match");
	expect(!FirstDifference("3 4\n", "3 5\n").empty(), "integers must match exactly");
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
		const std::string difference = FirstDifference(expected, actual);
		if (!difference.empty())
			Fail(label + ": output differs from the reference, " + difference);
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

/// Writing every frame of a three frame molecule, twice, from each frame.
void CheckAllFrames(const std::string & sourceDir, const WinPrefs & defaultPrefs) {
	WinPrefs prefs = defaultPrefs;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, &prefs, &progress);
	if (reader.ReadFile(sourceDir + "/tests/golden/inputs/ethanol_2frames.xyz") <= 0 ||
		data.GetNumFrames() != 2) {
		Fail("all frames: cannot read the two frame input");
		return;
	}
	// A third frame, so that the current frame can be before, between and after others.
	data.SetCurrentFrame(2);
	const Frame & second = *data.GetCurrentFramePtr();
	Frame * third = data.AddFrame(second.GetNumAtoms(), 0);
	for (long i = 0; i < second.GetNumAtoms(); i++) {
		CPoint3D position;
		second.GetAtomPosition(i, position);
		position.x += 1.0f;
		third->AddAtom(second.GetAtomType(i), position);
	}

	std::string expected;
	for (long frame = 1; frame <= data.GetNumFrames(); frame++) {
		data.SetCurrentFrame(frame);
		expected += "! Frame # " + std::to_string(frame) + "\n" +
					Capture([&](BufferFile & b) { mmp::WriteGamessData(b, data, prefs, false); });
	}

	for (long start = 1; start <= data.GetNumFrames(); start++) {
		data.SetCurrentFrame(start);
		const Frame * current = data.GetCurrentFramePtr();
		for (int pass = 1; pass <= 2; pass++) {
			const std::string label =
				"all frames from " + std::to_string(start) + ", export " + std::to_string(pass);
			const std::string difference = FirstDifference(
				expected,
				Capture([&](BufferFile & b) { mmp::WriteGamessData(b, data, prefs, true); }));
			if (!difference.empty()) Fail(label + ": " + difference);
			if (data.GetCurrentFrame() != start || data.GetCurrentFramePtr() != current)
				Fail(label + ": the current frame changed");
		}
	}
}

/// The XYZ text for the clipboard.
void CheckXYZText(const WinPrefs & defaultPrefs) {
	auto expect = [](const std::string & what, const std::string & expected,
					 const std::string & actual) {
		if (expected != actual)
			Fail("XYZ text, " + what + ": expected '" + expected + "' got '" + actual + "'");
	};
	MoleculeData built(NULL);
	Frame & frame = *built.GetCurrentFramePtr();
	expect("no atoms", "0\n\n", mmp::XYZText(frame, false));
	frame.AddAtom(8, CPoint3D(0.0f, 0.0f, 0.125f));
	frame.AddAtom(1, CPoint3D(0.0f, -0.75f, -0.5f));
	frame.AddAtom(17, CPoint3D(-10.5f, 0.75f, -0.5f));
	const std::string oxygen = "O      0.00000000     0.00000000     0.12500000\n";
	const std::string hydrogen = "H      0.00000000    -0.75000000    -0.50000000\n";
	const std::string chlorine = "Cl   -10.50000000     0.75000000    -0.50000000\n";
	const std::string all = "3\n\n" + oxygen + hydrogen + chlorine;
	expect("all atoms", all, mmp::XYZText(frame, false));
	expect("nothing selected", all, mmp::XYZText(frame, true));
	frame.SetAtomSelection(0, true);
	frame.SetAtomSelection(2, true);
	expect("two atoms selected", "2\n\n" + oxygen + chlorine, mmp::XYZText(frame, true));
	expect("selection ignored", all, mmp::XYZText(frame, false));

	const std::string path = "core_export_writers_test_clipboard.xyz";
	std::ofstream(path, std::ios::binary) << all;
	WinPrefs prefs = defaultPrefs;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, &prefs, &progress);
	const bool read = reader.ReadFile(path) > 0;
	std::remove(path.c_str());
	if (!read)
		Fail("XYZ text: the XYZ reader refuses it");
	else
		expect("read back", all, mmp::XYZText(*data.GetCurrentFramePtr(), false));
}

}	// namespace

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <source directory>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "core_export_writers_test: unable to load preferences\n");
		return 2;
	}
	SelfCheck();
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
	CheckAllFrames(source, defaultPrefs);
	CheckXYZText(defaultPrefs);
	std::printf("%d failure(s)\n", gFailures);
	return gFailures == 0 ? 0 : 1;
}
