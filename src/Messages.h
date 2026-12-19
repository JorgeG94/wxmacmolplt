/*
 * Messages from the core (readers, calculations) to the user.
 *
 * The core doesn't depend on a UI: messages go to a sink, stderr by default.
 * The application installs a sink that forwards them to the wx log, which
 * shows them in a dialog.
 */

#ifndef MMP_MESSAGES_H
#define MMP_MESSAGES_H

#if defined(__GNUC__) || defined(__clang__)
#define MMP_PRINTF_FORMAT(fmt, args) __attribute__((format(printf, fmt, args)))
#else
#define MMP_PRINTF_FORMAT(fmt, args)
#endif

enum MessageLevel {
	kMessageInfo,		///< Information or a problem the operation worked around.
	kMessageWarning		///< Something the user should check.
};

/// Receives each message, UTF-8 encoded.
typedef void (*MessageSink)(MessageLevel level, const char * message);

/// Installs the sink for all messages; NULL restores the stderr default.
void SetMessageSink(MessageSink sink);

/// printf-style message to the user.
void LogMessage(const char * format, ...) MMP_PRINTF_FORMAT(1, 2);
/// printf-style warning to the user.
void LogWarning(const char * format, ...) MMP_PRINTF_FORMAT(1, 2);
/// Shows message as is (no formatting).
void MessageAlert(const char * message);

#endif
