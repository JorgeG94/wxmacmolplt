/*
 * Messages from the core (readers, calculations) to the user.
 *
 * The core doesn't depend on a UI: messages go to a sink, stderr by default.
 * The application installs a sink that forwards them to the wx log, which
 * shows them in a dialog.
 * Diagnostics for developers, never shown to the user, go to Log.h instead.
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

/*
 * Questions to the user. The core asks through handlers the app installs;
 * without a UI the answer is "no" / "no file", so optional extra work is
 * skipped rather than blocking.
 */
#include <string>

typedef bool (*YesNoHandler)(const char * question);
typedef std::string (*FileChooser)(const char * prompt);
/// Installs the question handlers; NULL restores the no-UI defaults.
void SetQuestionHandlers(YesNoHandler yesNo, FileChooser chooseFile);
/// Asks a yes/no question; false without a UI.
bool AskYesNo(const char * question);
/// Asks for a file to open; empty (canceled) without a UI.
std::string ChooseFileToOpen(const char * prompt);

#endif
