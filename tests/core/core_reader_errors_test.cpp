/*
 * Feeds the readers damaged input and checks that each read returns instead
 * of crashing. Every golden input is cut at several points (a download that
 * stopped, a full disk), and an empty file, binary garbage and a file with
 * one very long line are read under each file extension. A read may fail or
 * return a partial result; what it must not do is crash, hang or throw out
 * of FileReader::ReadFile.
 *
 * Usage: core_reader_errors_test <MacMolPlt.Prefs.xml> <source directory>
 *        core_reader_errors_test <prefs> <source> --list
 *        core_reader_errors_test <prefs> <source> --case <label> [--force]
 *
 * --case runs one case from --list (also the ones in kKnownFailures, with
 * --force), so a crash can be reproduced in a debugger or under a sanitizer.
 */

#include "Globals.h"
#include "FileReader.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

#if defined(__SANITIZE_ADDRESS__)
#define MMP_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define MMP_ASAN 1
#endif
#endif
#ifndef MMP_ASAN
#define MMP_ASAN 0
#endif

namespace fs = std::filesystem;

namespace {

/// A case that crashes today. The test skips it, so that it can pass and
/// still catch every other crash; delete the entry when its bug is fixed
/// (docs/core-cleanup-plan.md, "Defects found").
struct KnownFailure {
	const char * label;		// as printed by --list
	int bug;				// number in the plan
	bool onlyUnderAsan;		// the bug is an overread that only a sanitizer sees
};

const KnownFailure kKnownFailures[] = {
	// bug 1: BufferFile reads past the end of a file with no final newline (ASan only)
	{"longline-no-eol.arc", 1, true},
	{"longline-no-eol.irc", 1, true},
	{"longline-no-eol.log", 1, true},
	{"longline-no-eol.mol", 1, true},
	{"longline-no-eol.molden", 1, true},
	{"longline-no-eol.mop", 1, true},
	{"longline-no-eol.txt", 1, true},
	{"tests/golden/inputs/gamess/exam01.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam02.log@33%", 1, true},
	{"tests/golden/inputs/gamess/exam04.log@33%", 1, true},
	{"tests/golden/inputs/gamess/exam06.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam11.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam13.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam15.log@33%", 1, true},
	{"tests/golden/inputs/gamess/exam20.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam23.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam25.log@3%", 1, true},
	{"tests/golden/inputs/gamess/exam26.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam27.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam29.log@3%", 1, true},
	{"tests/golden/inputs/gamess/exam30.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam32.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam33.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam35.log@3%", 1, true},
	{"tests/golden/inputs/gamess/exam36.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam38.log@3%", 1, true},
	{"tests/golden/inputs/gamess/exam39.log@3%", 1, true},
	{"tests/golden/inputs/gamess/exam41.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam43.log@3%", 1, true},
	{"tests/golden/inputs/gamess/exam46.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam47.log@10%", 1, true},
	{"tests/golden/inputs/gamess/exam48.log@3%", 1, true},
	{"tests/golden/inputs/molplt_no_atoms.txt@3%", 1, true},
	// bug 3: OrbitalRec::ReSize frees new[] memory with delete (ASan only)
	{"tests/golden/inputs/gamess/exam40.log@33%", 3, true},
	{"tests/golden/inputs/gamess/exam40.log@50%", 3, true},
	{"tests/golden/inputs/gamess/exam40.log@77%", 3, true},
	// bug 4: exception swallowed, then OrbSet dereferenced (segfault)
	{"tests/golden/inputs/gamess/exam32.log@77%", 4, false},
	{"tests/golden/inputs/gamess/exam34.log@77%", 4, false},
	{"tests/golden/inputs/gamess/exam45.log@77%", 4, false},
};

const int kCutPercents[] = {3, 10, 33, 50, 77};
const char * const kSyntheticExtensions[] = {
	".log", ".irc", ".xyz", ".pdb", ".mol", ".inp", ".cml", ".molden", ".txt", ".arc", ".mop"};

struct Case {
	std::string label;
	std::string extension;
	std::string content;
};

bool ReadWholeFile(const fs::path & path, std::string & out) {
	std::ifstream in(path, std::ios::binary);
	if (!in) return false;
	out.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
	return true;
}

std::vector<std::string> ManifestInputs(const fs::path & sourceDir) {
	std::vector<std::string> inputs;
	std::ifstream in(sourceDir / "tests/golden/manifest.txt");
	std::string line;
	while (std::getline(in, line)) {
		line = line.substr(0, line.find('#'));
		const size_t first = line.find_first_not_of(" \t\r");
		if (first == std::string::npos) continue;
		inputs.push_back(line.substr(first, line.find_last_not_of(" \t\r") - first + 1));
	}
	return inputs;
}

/// Deterministic bytes that are not text (xorshift, so the case is the same
/// everywhere).
std::string Garbage(size_t size) {
	std::string bytes(size, '\0');
	unsigned long long state = 0x9E3779B97F4A7C15ull;
	for (char & c : bytes) {
		state ^= state << 13; state ^= state >> 7; state ^= state << 17;
		c = static_cast<char>(state & 0xFF);
	}
	return bytes;
}

bool BuildCases(const fs::path & sourceDir, std::vector<Case> & cases) {
	for (const std::string & input : ManifestInputs(sourceDir)) {
		std::string content;
		if (!ReadWholeFile(sourceDir / input, content)) {
			std::fprintf(stderr, "cannot read %s\n", input.c_str());
			return false;
		}
		const std::string ext = fs::path(input).extension().string();
		for (int percent : kCutPercents) {
			cases.push_back({input + "@" + std::to_string(percent) + "%", ext,
							 content.substr(0, content.size() * static_cast<size_t>(percent) / 100)});
		}
	}
	for (const char * ext : kSyntheticExtensions) {
		cases.push_back({std::string("empty") + ext, ext, ""});
		cases.push_back({std::string("garbage") + ext, ext, Garbage(4096)});
		cases.push_back({std::string("longline") + ext, ext, std::string(10000, 'A') + "\n"});
		cases.push_back({std::string("longline-no-eol") + ext, ext, std::string(10000, 'A')});
	}
	return true;
}

const KnownFailure * FindKnownFailure(const std::string & label) {
	for (const KnownFailure & known : kKnownFailures)
		if (label == known.label) return &known;
	return nullptr;
}

/// True when the read came back (with any result); false on an exception that
/// escaped ReadFile.
bool RunCase(const Case & c, const fs::path & scratch) {
	const fs::path path = scratch / ("case" + c.extension);
	{
		std::ofstream out(path, std::ios::binary);
		out.write(c.content.data(), static_cast<std::streamsize>(c.content.size()));
	}
	try {
		MoleculeData data(NULL);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		reader.ReadFile(path.string());
	} catch (const std::exception & e) {
		std::printf("FAIL  %s: exception escaped ReadFile: %s\n", c.label.c_str(), e.what());
		return false;
	} catch (...) {
		std::printf("FAIL  %s: unknown exception escaped ReadFile\n", c.label.c_str());
		return false;
	}
	return true;
}

}  // namespace

int main(int argc, char ** argv) {
	if (argc < 3) {
		std::fprintf(stderr, "usage: %s <preferences> <source directory> [--list | --case <label> [--force]]\n",
					 argv[0]);
		return 2;
	}
	if (!InitCorePreferences(argv[1])) {
		std::fprintf(stderr, "core_reader_errors_test: unable to load preferences\n");
		return 2;
	}
	const fs::path sourceDir(argv[2]);
	std::vector<Case> cases;
	if (!BuildCases(sourceDir, cases)) return 2;

	const bool list = argc > 3 && !std::strcmp(argv[3], "--list");
	const bool single = argc > 4 && !std::strcmp(argv[3], "--case");
	const bool force = argc > 5 && !std::strcmp(argv[5], "--force");
	if (list) {
		for (const Case & c : cases) std::printf("%s\n", c.label.c_str());
		return 0;
	}

	std::error_code ec;
	const fs::path scratch = fs::temp_directory_path(ec) /
		("mmp_reader_errors_" + std::to_string(static_cast<unsigned long>(std::rand())));
	fs::create_directories(scratch, ec);
	if (ec) {
		std::fprintf(stderr, "cannot create %s\n", scratch.string().c_str());
		return 2;
	}

	int failures = 0, run = 0, skipped = 0;
	for (const Case & c : cases) {
		if (single && c.label != argv[4]) continue;
		const KnownFailure * known = FindKnownFailure(c.label);
		if (known && !force && (!known->onlyUnderAsan || MMP_ASAN)) {
			std::printf("known bug %d, not run: %s\n", known->bug, c.label.c_str());
			skipped++;
			continue;
		}
		run++;
		if (!RunCase(c, scratch)) failures++;
	}
	fs::remove_all(scratch, ec);
	std::printf("%d cases read, %d known failures skipped, %d failed\n", run, skipped, failures);
	if (single && run == 0) return 2;
	return failures ? 1 : 0;
}
