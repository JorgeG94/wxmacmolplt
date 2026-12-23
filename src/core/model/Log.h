/*
 * Diagnostics for developers and bug reports.
 *
 * Which to use:
 *	Messages.h	the user must see it (the app shows a dialog).
 *	Log.h		diagnostics; never a dialog, silent by default unless
 *				something is wrong.
 *
 * Levels:
 *	Debug	details for tracking down a problem (matrices, shader sources).
 *	Info	what the program is doing (a file read, the OpenGL in use).
 *	Warning	something unexpected that the program worked around.
 *	Error	something failed.
 * Don't log per atom, per line or per grid point.
 *
 * Warning and Error are written, to stderr by default. Environment variables,
 * read once when the log is first used:
 *	MMP_LOG=debug|info|warning|error|off	what to write.
 *	MMP_LOG_FILE=<path>						append to this file, not stderr.
 *
 * Any thread may log.
 */

#ifndef MMP_LOG_H
#define MMP_LOG_H

#include <functional>
#include <optional>
#include <string>

#include "Messages.h" // MMP_PRINTF_FORMAT

namespace mmp {

enum class LogLevel { Debug, Info, Warning, Error, Off };

/// One message; valid only during the sink call.
struct LogRecord {
	LogLevel level;
	double seconds;    ///< Since the log started (steady_clock).
	const char * file; ///< Basename of the source file.
	int line;
	const char * message; ///< UTF-8, any length.
};

/// Receives each record that passes the threshold. Calls are serialised. A sink
/// must not log or call SetLogSink (it would deadlock).
using LogSink = std::function<void(const LogRecord &)>;

/// Installs the sink for all records; an empty one restores the default
/// (stderr, or MMP_LOG_FILE).
void SetLogSink(LogSink sink);

/// Sets the threshold: records below it are dropped.
void SetLogLevel(LogLevel level);
LogLevel GetLogLevel();
/// True if a record of this level would be written; never for Off.
bool LogEnabled(LogLevel level);

/// debug, info, warning, error or off, in any case.
std::optional<LogLevel> ParseLogLevel(const char * text);

/// "[    0.123] warning Files.cpp:96: message", without a newline.
std::string FormatLogRecord(const LogRecord & record);

/// printf-style record; use the MMP_LOG_* macros.
void WriteLog(LogLevel level, const char * file, int line, const char * format, ...)
	MMP_PRINTF_FORMAT(4, 5);

/// Logs "<doing> failed: <what()>" for the exception being handled; a
/// UserCancel is logged at Info level. Call only inside a catch block.
void WriteCaughtException(const char * file, int line, const char * doing);

} // namespace mmp

// The arguments are only evaluated if the level is enabled.
#define MMP_LOG_AT(level, ...)                                                                     \
	do {                                                                                           \
		if (::mmp::LogEnabled(level)) ::mmp::WriteLog(level, __FILE__, __LINE__, __VA_ARGS__);     \
	} while (false)

#define MMP_LOG_DEBUG(...) MMP_LOG_AT(::mmp::LogLevel::Debug, __VA_ARGS__)
#define MMP_LOG_INFO(...) MMP_LOG_AT(::mmp::LogLevel::Info, __VA_ARGS__)
#define MMP_LOG_WARNING(...) MMP_LOG_AT(::mmp::LogLevel::Warning, __VA_ARGS__)
#define MMP_LOG_ERROR(...) MMP_LOG_AT(::mmp::LogLevel::Error, __VA_ARGS__)
/// For a catch (...) that carries on: says what was being done and why it failed.
#define MMP_LOG_CAUGHT(doing) ::mmp::WriteCaughtException(__FILE__, __LINE__, doing)

#endif
