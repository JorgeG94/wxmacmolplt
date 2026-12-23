/*
 * A failed write reaches the caller: the input deck writer returns 0, the
 * export writers throw FileError, and a BufferFile that could not be written
 * does not end the program. The full disk is /dev/full; those cases are
 * skipped where it does not exist. Also: a damaged $DATA group is reported.
 *
 * Usage: core_write_errors_test <preferences> <source directory>
 */

#include "Globals.h"
#include "BFiles.h"
#include "ExportWriters.h"
#include "FileReader.h"
#include "Frame.h"
#include "GlobalExceptions.h"
#include "InputData.h"
#include "Messages.h"
#include "MoleculeData.h"
#include "Progress.h"
#include "SurfaceTypes.h"
#include "TestPrefs.h"

#include <cstdio>
#include <fstream>
#include <functional>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

/// Fills the grid of a surface, as a calculation would.
class SceneBuilderTestAccess {
public:
	static void Fill(Surf3DBase & s, long points) {
		s.SetNumXGridPoints(points);
		s.SetNumYGridPoints(points);
		s.SetNumZGridPoints(points);
		s.NumGridPoints = points;
		s.AllocateGrid(points * points * points);
	}
};

namespace {

int gFailures = 0;
std::vector<std::string> gMessages;

void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

void CaptureMessage(MessageLevel, const char * message) { gMessages.push_back(message); }

using File = std::unique_ptr<FILE, int (*)(FILE *)>;

File FullDisk() { return File(std::fopen("/dev/full", "wb"), &std::fclose); }

/// True if write, given a BufferFile on a full disk, throws FileError.
bool ReportsFailure(const std::function<void(BufferFile &)> & write) {
	File file = FullDisk();
	BufferFile buffer(file.get(), true);
	try {
		write(buffer);
	} catch (const FileError & e) {
		return !std::string(e.what()).empty();
	}
	return false;
}

bool Read(MoleculeData & data, const std::string & path) {
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	return reader.ReadFile(path) > 0;
}

void CheckDeck(MoleculeData & data) {
	gMessages.clear();
	const long unwritable =
		data.GetInputData()->WriteInputFile("no/such/directory/deck.inp", &data, gPreferences);
	Check(unwritable == 0 && !gMessages.empty(), "a deck that cannot be opened is a failure");
	if (!FullDisk()) return;
	gMessages.clear();
	const long full = data.GetInputData()->WriteInputFile("/dev/full", &data, gPreferences);
	Check(full == 0 && !gMessages.empty(), "a deck that does not fit on the disk is a failure");
}

void CheckWriters(MoleculeData & data) {
	WinPrefs & prefs = *gPreferences;
	const struct {
		const char * name;
		std::function<void(BufferFile &)> write;
	} writers[] = {
		{"GAMESS $DATA", [&](BufferFile & b) { mmp::WriteGamessData(b, data, prefs, false); }},
		{"GAMESS $DATA, all frames",
		 [&](BufferFile & b) { mmp::WriteGamessData(b, data, prefs, true); }},
		{"energies", [&](BufferFile & b) { mmp::WriteTabbedEnergies(b, data, prefs, true); }},
		{"frequencies", [&](BufferFile & b) { mmp::WriteFrequencies(b, data); }},
		{"XYZ", [&](BufferFile & b) { mmp::WriteXYZ(b, data, prefs, true, false, false); }},
		{"MDL mol", [&](BufferFile & b) { mmp::WriteMDLMol(b, data, prefs); }},
		{"VRML", [&](BufferFile & b) { mmp::WriteVRML(b, data, prefs); }},
		{"POV-Ray", [&](BufferFile & b) { mmp::WritePOVRay(b, data, prefs); }},
	};
	for (const auto & w : writers)
		Check(ReportsFailure(w.write), std::string(w.name) + " on a full disk throws FileError");

	General3DSurface surface(gPreferences);
	SceneBuilderTestAccess::Fill(surface, 4);
	const struct {
		const char * name;
		Surface::exportFileType type;
	} formats[] = {{"text", Surface::TXTFILE}, {"CNS", Surface::CNSFILE}};
	// CCP4 export is not implemented: it writes nothing, so nothing can fail.
	for (const auto & format : formats)
		Check(ReportsFailure([&](BufferFile & b) { surface.Export(&b, format.type); }),
			  std::string(format.name) + " surface export on a full disk throws FileError");
}

/// A BufferFile that cannot write what it holds: destroying or closing it is safe.
void CheckBufferFile() {
	{
		File file = FullDisk();
		BufferFile buffer(file.get(), true);
		buffer.WriteLine(std::string(10000, 'x'), true);
	}
	Check(true, "destroying a BufferFile that cannot be written returns");
	OwnedBufferFile owned(new BufferFile(std::fopen("/dev/full", "wb"), true));
	owned->WriteLine("text", true);
	owned.reset();
	Check(true, "closing a BufferFile that cannot be written returns");
	Check(ReportsFailure([](BufferFile & b) {
			  b.WriteLine("text", true);
			  b.Flush();
		  }),
		  "Flush throws FileError for a short text");
}

/// A $DATA group that cannot be read is an error, or at least a warning.
void CheckDamagedData(const std::string & source) {
	std::ifstream in(source + "/tests/golden/inputs/water_rhf.inp", std::ios::binary);
	const std::string deck((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
	Check(!deck.empty(), "water_rhf.inp is readable");
	const size_t end = deck.rfind(" $END");
	const size_t atom = deck.find("O     8.0");
	if (end == std::string::npos || atom == std::string::npos) {
		Check(false, "water_rhf.inp has a $DATA group");
		return;
	}
	auto read = [](const std::string & text) {
		const char * path = "core_write_errors_test.inp";
		std::ofstream(path, std::ios::binary) << text;
		MoleculeData data(NULL);
		gMessages.clear();
		const bool opened = Read(data, path);
		std::remove(path);
		return opened;
	};
	Check(!read(deck.substr(0, end)), "a $DATA group without $END is refused");
	std::string garbled = deck;
	garbled.replace(atom, 9, "O     xxx");
	read(garbled);
	Check(!gMessages.empty(), "a garbled $DATA atom line is reported");
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 3 || !LoadTestPreferences(argv[1])) {
		std::printf("usage: core_write_errors_test <preferences> <source directory>\n");
		return 2;
	}
	SetMessageSink(CaptureMessage);
	const std::string source = argv[2];
	MoleculeData data(NULL);
	Check(Read(data, source + "/tests/golden/inputs/gamess/exam10.log"), "exam10.log reads");
	CheckDeck(data);
	CheckDamagedData(source);
	if (FullDisk()) {
		CheckWriters(data);
		CheckBufferFile();
	} else {
		std::printf("skip: no /dev/full\n");
	}
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
