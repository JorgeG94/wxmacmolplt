/*
 * Reading a preferences file that cannot be read: a directory (whose size is
 * not a size) is refused, a missing or empty file behaves as before, a file
 * that does not parse is not reported as read, and one that parses is.
 * Core library only.
 *
 * Usage: core_prefs_read_test <default prefs file>
 */

#include "Log.h"
#include "Messages.h"
#include "Prefs.h"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

int gFailures = 0;
std::vector<std::string> gAlerts;

void Check(bool ok, const std::string & what) {
	if (!ok) {
		std::printf("FAIL: %s\n", what.c_str());
		gFailures++;
	}
}

void CollectAlert(MessageLevel, const char * message) { gAlerts.push_back(message); }

bool SaysCannotOpen() {
	return gAlerts.size() == 1 &&
		   gAlerts[0].rfind("Unable to open default preferences file.", 0) == 0;
}

} // namespace

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <default prefs file>\n", argv[0]);
		return 2;
	}
	SetMessageSink(CollectAlert);
	int warnings = 0;
	mmp::SetLogSink([&warnings](const mmp::LogRecord & record) {
		if (record.level == mmp::LogLevel::Warning) warnings++;
	});

	// The working directory: a directory opens, but has no size.
	const std::string directory = ".";
	WinPrefs prefs;
	Check(!prefs.ReadDefaultPrefs(directory), "a directory is not the default preferences");
	Check(SaysCannotOpen(), "and the user is told the defaults cannot be opened");
	Check(warnings == 1, "and it is logged");

	gAlerts.clear();
	Check(!prefs.ReadUserPrefs(directory), "a directory is not the user preferences");
	Check(gAlerts.empty(), "and is passed over as a missing file is");
	Check(warnings == 2, "but is logged");

	const char * missing = "prefs_read_test_missing.xml";
	Check(!prefs.ReadDefaultPrefs(missing) && SaysCannotOpen(),
		  "a missing default file is reported");
	gAlerts.clear();
	Check(!prefs.ReadUserPrefs(missing) && gAlerts.empty(), "a missing user file is silent");

	const char * empty = "prefs_read_test_empty.xml";
	std::ofstream(empty, std::ios::binary).close();
	Check(prefs.ReadDefaultPrefs(empty) && gAlerts.empty(), "an empty file reads as no settings");
	Check(!prefs.ReadUserPrefs(empty), "an empty user file is not a preferences file");
	std::remove(empty);

	const char * corrupt = "prefs_read_test_corrupt.xml";
	for (const char * text : {"not preferences\n", "<MacMolPltPrefs><unclosed>\n", " \n"}) {
		std::ofstream(corrupt, std::ios::binary) << text;
		gAlerts.clear();
		Check(!prefs.ReadDefaultPrefs(corrupt),
			  std::string("a default file that does not parse is not read: ") + text);
		Check(!prefs.ReadUserPrefs(corrupt), "nor is such a user file");
		PreferenceSet set;
		Check(!set.Load(corrupt), "and a preference set does not load it");
	}
	std::remove(corrupt);
	gAlerts.clear();

	gAlerts.clear();
	Check(prefs.ReadUserPrefs(argv[1]) && gAlerts.empty(),
		  "a preferences file that parses is read");

	gAlerts.clear();
	Check(prefs.ReadDefaultPrefs(argv[1]) && gAlerts.empty(), "the shipped defaults read");
	Check(warnings == 2, "without a warning");

	mmp::SetLogSink({});
	SetMessageSink(nullptr);
	if (gFailures == 0) std::printf("prefs read: all checks passed\n");
	return gFailures == 0 ? 0 : 1;
}
