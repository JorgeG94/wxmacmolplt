/*
 * Reads the files of metalquicha and terco, and the trajectory xyz files both
 * write. The inputs are small files this test writes to a temporary directory.
 *
 * Usage: core_program_readers_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

#ifdef _WIN32
#include <process.h>
#define MMP_GETPID _getpid
#else
#include <unistd.h>
#define MMP_GETPID getpid
#endif

namespace fs = std::filesystem;

namespace {

int failures = 0;
fs::path scratch;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

bool Near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

std::string Write(const std::string & name, const std::string & content) {
	const fs::path path = scratch / name;
	fs::create_directories(path.parent_path());
	std::ofstream out(path, std::ios::binary);
	out << content;
	return path.string();
}

/// One file read into fresh molecule data.
struct Loaded {
	MoleculeData data{NULL};
	Progress progress;
	FileReader reader{&data, gPreferences, &progress};
	long result = 0;

	explicit Loaded(const std::string & path) { result = reader.ReadFile(path); }
	std::string Message() const { return reader.AbortMessage() ? reader.AbortMessage() : ""; }
	Frame & At(long index) {
		Frame * frame = data.GetFirstFrame();
		while (index-- > 0 && frame->GetNextFrame()) frame = frame->GetNextFrame();
		return *frame;
	}
};

void TestTrajectoryEnergies() {
	const std::string atom = "1\n";
	const std::string path =
		Write("energies.xyz", atom + "step 1  E =      -74.962005712279 Hartree\nH 0 0 0\n" + atom +
								  "step 2   E = -76.125\nH 0 0 0\n" + atom +
								  "image 1 of 3   E = -1.5\nH 0 0 0\n" + atom +
								  "Energy = -2.5\nH 0 0 0\n" + atom + "-3.5 E = 9\nH 0 0 0\n" +
								  atom + "TE = 4 BE=5 E 6\nH 0 0 0\n");
	Loaded xyz(path);
	CHECK(xyz.result > 0);
	CHECK(xyz.data.GetNumFrames() == 6);
	const double expected[6] = {-74.962005712279, -76.125, -1.5, -2.5, -3.5, 0.0};
	for (long i = 0; i < 6; i++) CHECK(Near(xyz.At(i).GetEnergy(), expected[i], 1e-9));
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!InitCorePreferences(argv[1])) {
		std::fprintf(stderr, "core_program_readers_test: unable to load preferences\n");
		return 2;
	}
	scratch = fs::temp_directory_path() /
			  ("mmp_program_readers_" + std::to_string(static_cast<unsigned long>(MMP_GETPID())));
	fs::create_directories(scratch);

	TestTrajectoryEnergies();

	std::error_code ec;
	fs::remove_all(scratch, ec);
	std::printf("%d failures\n", failures);
	return failures ? 1 : 0;
}
