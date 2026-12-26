/*
 * Feeds the readers damaged input and checks that each read returns instead
 * of crashing. Every golden input is cut at several points (a download that
 * stopped, a full disk), and an empty file, binary garbage and a file with
 * one very long line are read under each file extension. No read may crash,
 * hang or throw out of FileReader::ReadFile, and a GAMESS log that is cut
 * must be refused: its last line is missing. Other formats have no such line,
 * so a cut between two of their structures looks like a whole file.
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
#include "TestPrefs.h"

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

#ifdef _WIN32
#include <process.h>
#define MMP_GETPID _getpid
#else
#include <unistd.h>
#define MMP_GETPID getpid
#endif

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

const std::vector<KnownFailure> kKnownFailures = {};

const int kCutPercents[] = {3, 10, 33, 50, 77};
const char * const kSyntheticExtensions[] = {".log", ".irc",  ".xyz",    ".pdb", ".mol",
											 ".inp", ".cml",  ".molden", ".txt", ".arc",
											 ".mop", ".json", ".toml"};

struct Case {
	std::string label;
	std::string extension;
	std::string content;
	bool mustBeRefused = false;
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
							 content.substr(0, content.size() * static_cast<size_t>(percent) / 100),
							 ext == ".log"});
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

/// True when the read came back, with a refusal if there must be one; false
/// on an exception that escaped ReadFile.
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
		const long result = reader.ReadFile(path.string());
		if (result > 0 && c.mustBeRefused) {
			std::printf("FAIL  %s: a cut log was read\n", c.label.c_str());
			return false;
		}
		if (result <= 0 && !reader.AbortMessage()) {
			std::printf("FAIL  %s: refused without a reason\n", c.label.c_str());
			return false;
		}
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
	if (!LoadTestPreferences(argv[1])) {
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
		("mmp_reader_errors_" + std::to_string(static_cast<unsigned long>(MMP_GETPID())));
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
