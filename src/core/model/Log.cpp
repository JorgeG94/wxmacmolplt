// getenv and fopen are fine here; keep MSVC's /WX quiet about them.
#define _CRT_SECURE_NO_WARNINGS

#include "Log.h"
#include "GlobalExceptions.h"

#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <utility>
#include <vector>

namespace mmp {
namespace {

/// The threshold before the environment has been read.
constexpr int kUnset = -1;
std::atomic<int> gThreshold{kUnset};

const char * LevelName(LogLevel level) {
	switch (level) {
		case LogLevel::Debug:
			return "debug";
		case LogLevel::Info:
			return "info";
		case LogLevel::Warning:
			return "warning";
		case LogLevel::Error:
			return "error";
		case LogLevel::Off:
			break;
	}
	return "off";
}

const char * Basename(const char * path) {
	const char * name = path;
	for (const char * c = path; *c; c++) {
		if (*c == '/' || *c == '\\') name = c + 1;
	}
	return name;
}

struct LogState {
	std::mutex mutex;      ///< Guards sink and serialises its calls.
	LogSink sink;          ///< Empty: the default.
	FILE * file = nullptr; ///< MMP_LOG_FILE; null: stderr. Never closed.
	const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();

	LogState();
	double Seconds() const {
		return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
	}
	void Send(const LogRecord & record);
};

void LogState::Send(const LogRecord & record) {
	std::lock_guard<std::mutex> lock(mutex);
	if (sink) {
		sink(record);
		return;
	}
	FILE * out = file ? file : stderr;
	const std::string text = FormatLogRecord(record);
	fprintf(out, "%s\n", text.c_str());
	fflush(out);
}

LogState::LogState() {
	const char * levelText = std::getenv("MMP_LOG");
	if (levelText && !*levelText) levelText = nullptr;
	const std::optional<LogLevel> level = ParseLogLevel(levelText);
	const LogLevel threshold = level.value_or(LogLevel::Warning);

	const char * path = std::getenv("MMP_LOG_FILE");
	if (path && *path) file = std::fopen(path, "a");

	// Problems with the settings themselves. This runs while the state is being
	// constructed, so they are sent directly rather than through WriteLog.
	if (levelText && !level) {
		const std::string message = std::string("unknown MMP_LOG level '") + levelText +
									"'; use debug, info, warning, error or off";
		Send({LogLevel::Warning, Seconds(), Basename(__FILE__), __LINE__, message.c_str()});
	}
	if (path && *path && !file && threshold != LogLevel::Off) {
		const std::string message =
			std::string("can't open MMP_LOG_FILE '") + path + "'; logging to stderr";
		Send({LogLevel::Warning, Seconds(), Basename(__FILE__), __LINE__, message.c_str()});
	}
	gThreshold.store(static_cast<int>(threshold));
}

LogState & State() {
	// Never destroyed: destructors of other static objects may still log while
	// the program exits.
	static LogState * state = [] {
		const int savedErrno = errno; // a caller may be about to report it
		LogState * created = new LogState;
		errno = savedErrno;
		return created;
	}();
	return *state;
}

int Threshold() {
	int threshold = gThreshold.load(std::memory_order_relaxed);
	if (threshold == kUnset) {
		State();
		threshold = gThreshold.load();
	}
	return threshold;
}

} // namespace

void SetLogSink(LogSink sink) {
	LogState & state = State();
	std::lock_guard<std::mutex> lock(state.mutex);
	state.sink = std::move(sink);
}

void SetLogLevel(LogLevel level) {
	State(); // so that reading the environment can't override this later
	gThreshold.store(static_cast<int>(level));
}

LogLevel GetLogLevel() { return static_cast<LogLevel>(Threshold()); }

bool LogEnabled(LogLevel level) {
	return level != LogLevel::Off && static_cast<int>(level) >= Threshold();
}

std::optional<LogLevel> ParseLogLevel(const char * text) {
	if (!text) return std::nullopt;
	std::string lower(text);
	for (char & c : lower) {
		if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
	}
	for (LogLevel level :
		 {LogLevel::Debug, LogLevel::Info, LogLevel::Warning, LogLevel::Error, LogLevel::Off}) {
		if (lower == LevelName(level)) return level;
	}
	return std::nullopt;
}

std::string FormatLogRecord(const LogRecord & record) {
	char time[32];
	std::snprintf(time, sizeof(time), "[%9.3f] ", record.seconds);
	return std::string(time) + LevelName(record.level) + " " + record.file + ":" +
		   std::to_string(record.line) + ": " + record.message;
}

void WriteLog(LogLevel level, const char * file, int line, const char * format, ...) {
	if (!LogEnabled(level)) return;

	va_list args, copy;
	va_start(args, format);
	va_copy(copy, args);
	// Logging must not throw: callers report failures, out of memory included.
	try {
		char shortText[512];
		std::vector<char> longText;
		const char * message = shortText;
		const int length = std::vsnprintf(shortText, sizeof(shortText), format, args);
		if (length >= static_cast<int>(sizeof(shortText))) {
			longText.resize(static_cast<size_t>(length) + 1);
			std::vsnprintf(longText.data(), longText.size(), format, copy);
			message = longText.data();
		}
		if (length >= 0) {
			LogState & state = State();
			state.Send({level, state.Seconds(), Basename(file), line, message});
		}
	} catch (...) {
		// The record is lost; there is nowhere left to report that.
	}
	va_end(copy);
	va_end(args);
}

void WriteCaughtException(const char * file, int line, const char * doing) {
	try {
		throw; // the exception the caller is handling
	} catch (const std::exception & e) {
		WriteLog(LogLevel::Error, file, line, "%s failed: %s", doing, e.what());
	} catch (const UserCancel &) {
		WriteLog(LogLevel::Info, file, line, "%s was canceled", doing);
	} catch (...) { // nothing to report but that it happened
		WriteLog(LogLevel::Error, file, line, "%s failed: unknown exception", doing);
	}
}

} // namespace mmp
