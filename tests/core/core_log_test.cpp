// Tests for the diagnostic log (src/core/model/Log.h).
//
//	core_log_test						the API
//	core_log_test env-file <path>		MMP_LOG=debug, MMP_LOG_FILE=<path>
//	core_log_test env-bad-level <path>	MMP_LOG=loud, MMP_LOG_FILE=<path>
//	core_log_test env-bad-file <path>	MMP_LOG_FILE can't be opened; stderr is
//										redirected to <path>
// The environment is read at the first use of the log, so each mode that
// depends on it is a run of its own.

// getenv, fopen and freopen are fine here; keep MSVC's /WX quiet about them.
#define _CRT_SECURE_NO_WARNINGS

#include "GlobalExceptions.h"
#include "Log.h"
#include "Messages.h"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using mmp::LogLevel;

namespace {

int failures = 0;

// stdout, because some tests capture stderr.
void Check(bool ok, const char * what) {
	if (!ok) {
		std::printf("FAILED: %s\n", what);
		failures++;
	}
}

struct Record {
	LogLevel level;
	double seconds;
	std::string file;
	int line;
	std::string message;
};

std::vector<Record> records;

void Capture(const mmp::LogRecord & r) {
	records.push_back({r.level, r.seconds, r.file, r.line, r.message});
}

std::string ReadText(const char * path) {
	std::ifstream in(path, std::ios::binary);
	std::ostringstream text;
	text << in.rdbuf();
	return text.str();
}

bool Contains(const std::string & text, const char * part) {
	return text.find(part) != std::string::npos;
}

void UnsetEnvironment(const char * name) {
#ifdef _WIN32
	_putenv_s(name, "");
#else
	unsetenv(name);
#endif
}

int evaluations = 0;
int Evaluate() { return ++evaluations; }

void TestCaughtException() {
	mmp::SetLogSink(Capture);
	mmp::SetLogLevel(LogLevel::Debug);
	records.clear();
	try {
		throw DataError();
	} catch (...) {
		MMP_LOG_CAUGHT("reading");
	}
	try {
		throw UserCancel();
	} catch (...) {
		MMP_LOG_CAUGHT("reading");
	}
	try {
		throw 1;
	} catch (...) {
		MMP_LOG_CAUGHT("reading");
	}
	Check(records.size() == 3, "each caught exception is logged");
	if (records.size() == 3) {
		Check(records[0].level == LogLevel::Error &&
				  records[0].message == std::string("reading failed: ") + DataError().what(),
			  "what() is logged as an error");
		Check(records[1].level == LogLevel::Info, "a cancel is not an error");
		Check(records[2].level == LogLevel::Error &&
				  Contains(records[2].message, "unknown exception"),
			  "an exception without what() is logged");
	}
	mmp::SetLogLevel(LogLevel::Warning);
	mmp::SetLogSink(mmp::LogSink());
}

void TestThreshold() {
	Check(mmp::GetLogLevel() == LogLevel::Warning, "default level is warning");
	mmp::SetLogSink(Capture);

	const LogLevel levels[] = {LogLevel::Debug, LogLevel::Info, LogLevel::Warning, LogLevel::Error,
							   LogLevel::Off};
	for (int threshold = 0; threshold < 5; threshold++) {
		mmp::SetLogLevel(levels[threshold]);
		Check(mmp::GetLogLevel() == levels[threshold], "level is stored");
		records.clear();
		evaluations = 0;
		MMP_LOG_DEBUG("%d", Evaluate());
		MMP_LOG_INFO("%d", Evaluate());
		MMP_LOG_WARNING("%d", Evaluate());
		MMP_LOG_ERROR("%d", Evaluate());
		const size_t expected = static_cast<size_t>(4 - threshold);
		Check(records.size() == expected, "records below the threshold are dropped");
		Check(evaluations == 4 - threshold, "disabled arguments are not evaluated");
		for (size_t i = 0; i < records.size(); i++) {
			Check(records[i].level == levels[threshold + static_cast<int>(i)], "record level");
		}
		for (int i = 0; i < 4; i++) {
			Check(mmp::LogEnabled(levels[i]) == (i >= threshold), "LogEnabled");
		}
		Check(!mmp::LogEnabled(LogLevel::Off), "Off is never enabled");
	}

	records.clear();
	mmp::SetLogLevel(LogLevel::Debug);
	mmp::WriteLog(LogLevel::Off, "x.cpp", 1, "never");
	mmp::SetLogLevel(LogLevel::Error);
	mmp::WriteLog(LogLevel::Info, "x.cpp", 1, "never");
	Check(records.empty(), "WriteLog applies the threshold too");
}

void TestMacros() {
	mmp::SetLogSink(Capture);
	mmp::SetLogLevel(LogLevel::Info);
	records.clear();
	bool elseTaken = false;
	for (int i = 0; i < 2; i++) {
		if (i == 0)
			MMP_LOG_INFO("first");
		else
			elseTaken = true;
	}
	Check(elseTaken && records.size() == 1, "macro in an unbraced if/else");

	records.clear();
	const int line = __LINE__ + 1;
	MMP_LOG_ERROR("%s=%d", "value", 7);
	Check(records.size() == 1, "one record");
	if (records.size() == 1) {
		Check(records[0].message == "value=7", "message is formatted");
		Check(records[0].file == "core_log_test.cpp", "file is the basename");
		Check(records[0].line == line, "line");
		Check(records[0].seconds >= 0.0 && records[0].seconds < 600.0, "seconds");
	}
}

void TestParseAndFormat() {
	Check(mmp::ParseLogLevel("debug") == LogLevel::Debug, "parse debug");
	Check(mmp::ParseLogLevel("Info") == LogLevel::Info, "parse Info");
	Check(mmp::ParseLogLevel("WARNING") == LogLevel::Warning, "parse WARNING");
	Check(mmp::ParseLogLevel("error") == LogLevel::Error, "parse error");
	Check(mmp::ParseLogLevel("oFf") == LogLevel::Off, "parse oFf");
	Check(!mmp::ParseLogLevel("warn"), "reject warn");
	Check(!mmp::ParseLogLevel("debugx"), "reject debugx");
	Check(!mmp::ParseLogLevel(""), "reject empty");
	Check(!mmp::ParseLogLevel(nullptr), "reject null");

	const mmp::LogRecord record = {LogLevel::Warning, 0.123, "Files.cpp", 96, "message"};
	Check(mmp::FormatLogRecord(record) == "[    0.123] warning Files.cpp:96: message",
		  "record format");
}

void TestLongMessage() {
	mmp::SetLogSink(Capture);
	mmp::SetLogLevel(LogLevel::Info);
	// Around the internal buffer's size, and well past 4 KB.
	for (size_t length : {511u, 512u, 513u, 10000u}) {
		const std::string text(length, 'x');
		records.clear();
		MMP_LOG_INFO("%s", text.c_str());
		Check(records.size() == 1 && records[0].message == text, "long message is whole");
	}
}

void TestThreads() {
	constexpr int kThreads = 8, kItems = 500;
	std::atomic<int> inside{0};
	std::atomic<int> overlaps{0};
	// No lock here: the log promises to serialise the calls.
	std::vector<std::string> messages;
	mmp::SetLogSink([&](const mmp::LogRecord & r) {
		if (inside.fetch_add(1) != 0) overlaps++;
		std::this_thread::yield();
		messages.push_back(r.message);
		inside--;
	});
	mmp::SetLogLevel(LogLevel::Info);
	std::vector<std::thread> threads;
	for (int t = 0; t < kThreads; t++) {
		threads.emplace_back([t] {
			for (int i = 0; i < kItems; i++) MMP_LOG_INFO("%d %d end", t, i);
		});
	}
	for (std::thread & thread : threads) thread.join();
	mmp::SetLogSink(nullptr);

	Check(overlaps == 0, "sink calls don't overlap");
	Check(messages.size() == static_cast<size_t>(kThreads) * kItems, "record count");
	std::vector<int> seen(kThreads * kItems, 0);
	bool whole = true;
	for (const std::string & message : messages) {
		int t = -1, i = -1, used = 0;
		if (std::sscanf(message.c_str(), "%d %d end%n", &t, &i, &used) != 2 ||
			used != static_cast<int>(message.size()) || t < 0 || t >= kThreads || i < 0 ||
			i >= kItems) {
			whole = false;
		} else {
			seen[t * kItems + i]++;
		}
	}
	Check(whole, "records are whole");
	bool once = true;
	for (int count : seen) once = once && count == 1;
	Check(once, "each record arrives once");
}

void IgnoreMessage(MessageLevel, const char *) {}

void TestUserMessages() {
	mmp::SetLogSink(Capture);
	SetMessageSink(IgnoreMessage);

	mmp::SetLogLevel(LogLevel::Warning);
	records.clear();
	LogWarning("quiet");
	Check(records.empty(), "user messages are Info, so quiet by default");

	mmp::SetLogLevel(LogLevel::Info);
	records.clear();
	LogMessage("read %d frames", 3);
	LogWarning("odd %s", "bond");
	MessageAlert("100% alert");
	Check(records.size() == 3, "each user message is logged");
	if (records.size() == 3) {
		for (const Record & record : records) {
			Check(record.level == LogLevel::Info, "user message level");
		}
		Check(records[0].message == "to user: read 3 frames", "LogMessage record");
		Check(records[1].message == "to user, warning: odd bond", "LogWarning record");
		Check(records[2].message == "to user: 100% alert", "MessageAlert record");
	}
	SetMessageSink(nullptr);
}

void TestDefaultSink(const char * path) {
	mmp::SetLogSink(Capture);
	mmp::SetLogLevel(LogLevel::Warning);
	mmp::SetLogSink(nullptr);
	if (!std::freopen(path, "w", stderr)) {
		Check(false, "redirect stderr");
		return;
	}
	records.clear();
	MMP_LOG_WARNING("back to %s", "stderr");
	std::fflush(stderr);
	const std::string text = ReadText(path);
	Check(records.empty(), "the old sink is gone");
	Check(Contains(text, "] warning core_log_test.cpp:"), "default sink format");
	Check(Contains(text, ": back to stderr\n"), "default sink writes to stderr");
}

void TestEnvironmentFile(const char * path) {
	std::remove(path);
	{
		std::ofstream out(path, std::ios::binary);
		out << "earlier run\n";
	}
	Check(mmp::GetLogLevel() == LogLevel::Debug, "MMP_LOG sets the level");
	MMP_LOG_DEBUG("to the file %d", 1);
	// Read while the log still has the file open: each record is flushed.
	std::string text = ReadText(path);
	Check(text.compare(0, 12, "earlier run\n") == 0, "the file is appended to");
	Check(Contains(text, "] debug core_log_test.cpp:") && Contains(text, ": to the file 1\n"),
		  "record in MMP_LOG_FILE");

	mmp::SetLogSink(Capture);
	MMP_LOG_ERROR("to the sink");
	mmp::SetLogSink(nullptr);
	MMP_LOG_ERROR("to the file again");
	text = ReadText(path);
	Check(!Contains(text, "to the sink"), "a custom sink replaces the file");
	Check(Contains(text, ": to the file again\n"), "restoring the default returns to the file");
}

void TestEnvironmentBadLevel(const char * path) {
	std::remove(path);
	Check(mmp::GetLogLevel() == LogLevel::Warning, "unknown level keeps the default");
	const std::string text = ReadText(path);
	Check(Contains(text, "] warning ") && Contains(text, "'loud'") &&
			  Contains(text, "debug, info, warning, error or off"),
		  "unknown level is reported with the valid ones");
}

void TestEnvironmentBadFile(const char * path) {
	if (!std::freopen(path, "w", stderr)) {
		Check(false, "redirect stderr");
		return;
	}
	MMP_LOG_WARNING("still logged");
	std::fflush(stderr);
	const std::string text = ReadText(path);
	Check(Contains(text, "can't open MMP_LOG_FILE"), "unopenable file is reported");
	Check(Contains(text, ": still logged\n"), "unopenable file falls back to stderr");
}

} // namespace

int main(int argc, char ** argv) {
	if (argc == 3 && std::strcmp(argv[1], "env-file") == 0) {
		TestEnvironmentFile(argv[2]);
	} else if (argc == 3 && std::strcmp(argv[1], "env-bad-level") == 0) {
		TestEnvironmentBadLevel(argv[2]);
	} else if (argc == 3 && std::strcmp(argv[1], "env-bad-file") == 0) {
		TestEnvironmentBadFile(argv[2]);
	} else if (argc == 1) {
		// The caller's settings must not change the results.
		UnsetEnvironment("MMP_LOG");
		UnsetEnvironment("MMP_LOG_FILE");
		TestThreshold();
		TestMacros();
		TestParseAndFormat();
		TestLongMessage();
		TestThreads();
		TestCaughtException();
		TestUserMessages();
		TestDefaultSink("core_log_test.stderr.txt");
	} else {
		std::printf("core_log_test: bad arguments\n");
		return 2;
	}
	if (failures != 0) return 1;
	std::printf("core_log_test: all passed\n");
	return 0;
}
