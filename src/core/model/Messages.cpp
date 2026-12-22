#include "Messages.h"

#include "Log.h"

#include <cstdarg>
#include <cstdio>
#include <string>
#include <vector>

static void StderrSink(MessageLevel level, const char * message) {
	fprintf(stderr, "%s%s\n", level == kMessageWarning ? "warning: " : "", message);
}

static MessageSink gMessageSink = StderrSink;

void SetMessageSink(MessageSink sink) {
	gMessageSink = sink ? sink : StderrSink;
}

// Every user message is also logged, at Info even for warnings: the default
// threshold would otherwise print those twice on stderr.
static void Send(MessageLevel level, const char * message) {
	MMP_LOG_INFO("to user%s: %s", level == kMessageWarning ? ", warning" : "", message);
	gMessageSink(level, message);
}

static void Emit(MessageLevel level, const char * format, va_list args) {
	va_list copy;
	va_copy(copy, args);
	int len = vsnprintf(NULL, 0, format, copy);
	va_end(copy);
	if (len < 0) return;
	std::vector<char> buffer(len + 1);
	vsnprintf(buffer.data(), buffer.size(), format, args);
	Send(level, buffer.data());
}

void LogMessage(const char * format, ...) {
	va_list args;
	va_start(args, format);
	Emit(kMessageInfo, format, args);
	va_end(args);
}

void LogWarning(const char * format, ...) {
	va_list args;
	va_start(args, format);
	Emit(kMessageWarning, format, args);
	va_end(args);
}

void MessageAlert(const char * message) { Send(kMessageInfo, message ? message : ""); }

static bool NoUIYesNo(const char *) { return false; }
static std::string NoUIChooseFile(const char *) { return std::string(); }
static YesNoHandler gYesNo = NoUIYesNo;
static FileChooser gChooseFile = NoUIChooseFile;

void SetQuestionHandlers(YesNoHandler yesNo, FileChooser chooseFile) {
	gYesNo = yesNo ? yesNo : NoUIYesNo;
	gChooseFile = chooseFile ? chooseFile : NoUIChooseFile;
}

bool AskYesNo(const char * question) { return gYesNo(question); }

std::string ChooseFileToOpen(const char * prompt) { return gChooseFile(prompt); }
