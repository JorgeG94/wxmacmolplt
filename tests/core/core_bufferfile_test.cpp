/*
 * BufferFile::WriteLine: ordinary lines, wrapping, and lines longer than the
 * file buffer (which used to be copied past the end of the buffer).
 *
 * Usage: core_bufferfile_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "Prefs.h"
#include "BFiles.h"
#include "GlobalExceptions.h"
#include "Messages.h"
#include "myFiles.h"
#include "TestPrefs.h"

#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <type_traits>
#include <vector>

// The buffer pointer refers to the object's own storage (or the caller's memory).
static_assert(!std::is_copy_constructible<BufferFile>::value, "BufferFile must not be copied");
static_assert(!std::is_copy_assignable<BufferFile>::value, "BufferFile must not be copied");
// The .dat file is handed to the caller with its owner.
static_assert(std::is_same<decltype(OpenDatFile()), OwnedBufferFile>::value, "OpenDatFile gives ownership");

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

template <typename Writer>
static std::string WriteToTemp(Writer write) {
	FILE * f = tmpfile();
	if (!f) return std::string("<no tmpfile>");
	{
		BufferFile out(f, true);
		write(out);
	}
	std::string text;
	rewind(f);
	char chunk[4096];
	size_t n;
	while ((n = fread(chunk, 1, sizeof(chunk), f)) > 0) text.append(chunk, n);
	fclose(f);
	return text;
}

/// A file of numbered lines, longer than the file buffer so reading refills it.
static FILE * NumberedLinesFile(long lines) {
	FILE * f = tmpfile();
	if (!f) return NULL;
	for (long i = 0; i < lines; i++) fprintf(f, "line %ld\n", i);
	rewind(f);
	return f;
}

static std::string LineText(long i) { return "line " + std::to_string(i); }

/// Reading from a file: the buffer is refilled several times and the file is closed.
static void CheckFileMode() {
	const long lines = 120000;	// well over kBufferSize bytes
	FILE * f = NumberedLinesFile(lines);
	Check(f != NULL, "temp file for reading");
	if (!f) return;
	BufferFile * in = new BufferFile(f, false);
	Check(in->GetFileSize() > 2 * kBufferSize, "file is larger than the buffer");
	char line[kMaxLineLength];
	bool allRight = true;
	for (long i = 0; i < lines; i++) {
		in->GetLine(line);
		if (LineText(i) != line) allRight = false;
	}
	Check(allRight, "every line read back through buffer refills");
	Check(in->Eof(), "at the end after the last line");
	in->FinishBlock();	// the outermost block is never popped
	Check(in->GetFilePos() == in->GetFileSize(), "finishing the outermost block moves to its end");
	in->SetFilePos(0);
	in->GetLine(line);
	Check(LineText(0) == line, "first line after rewinding");
	in->CloseFile();	// flushes, closes the FILE and deletes the object
}

/// Nested read blocks: far more than the initial capacity, then unwound in order.
static void CheckBlocks() {
	std::string text;
	for (long i = 0; i < 5000; i++) text += LineText(i) + "\n";
	std::vector<char> memory(text.begin(), text.end());
	memory.push_back('\0');
	BufferFile in(memory.data(), (long) text.size());
	Check(in.GetFileSize() == (FileOffset) text.size(), "memory mode size");
	Check(in.BytesLeftInBlock() == (FileOffset) text.size(), "whole text in the first block");

	const int depth = 1000;	// each block ends one byte earlier than the one it is nested in
	for (int d = 0; d < depth; d++) in.SetBlockLength((long) text.size() - 1 - d);
	Check(in.BytesLeftInBlock() == (FileOffset) text.size() - depth, "innermost block limits the read");
	bool threw = false;
	try {
		in.SetBlockLength((long) text.size());	// beyond the enclosing block
	} catch (...) {
		threw = true;
	}
	Check(threw, "a block longer than its enclosing block is refused");
	bool unwound = true;
	for (int d = depth - 1; d >= 0; d--) {
		in.FinishBlock();	// moves to the end of the block it closes
		if (in.GetFilePos() != (FileOffset) text.size() - 1 - d) unwound = false;
	}
	Check(unwound, "blocks unwind in reverse order");
	Check(in.BytesLeftInBlock() == 1, "back in the outermost block");
	in.SetFilePos(0);
	char line[kMaxLineLength];
	in.GetLine(line);
	in.GetLine(line);
	Check(LineText(1) == line, "memory mode reads lines");
	Check(memory[0] == 'l', "the caller's memory is left alone");
}

/// Writing to a file, then reading the same bytes back.
static void CheckWriteThenRead() {
	FILE * f = tmpfile();
	Check(f != NULL, "temp file for writing");
	if (!f) return;
	{
		BufferFile out(f, true);
		for (long i = 0; i < 40000; i++) out.PutText((LineText(i) + "\n").c_str());
	}	// destructor flushes
	rewind(f);
	BufferFile in(f, false);
	char line[kMaxLineLength];
	in.SetFilePos(0);
	long checked = 0;
	for (long i = 0; i < 40000; i++) {
		in.GetLine(line);
		if (LineText(i) == line) checked++;
	}
	Check(checked == 40000, "written lines read back");
	fclose(f);
}

static std::string gDatPath;	///< what the file chooser below answers
static std::string ChooseDat(const char *) { return gDatPath; }

/// The descriptor the next file opened gets: the lowest free one.
static int NextDescriptor() {
	FILE * f = tmpfile();
	if (!f) return -1;
#ifdef _WIN32
	const int fd = _fileno(f);
#else
	const int fd = fileno(f);
#endif
	fclose(f);
	return fd;
}

/// OpenDatFile: the owner it returns closes the FILE, and so does a failure to make one.
static void CheckOpenDatFile() {
	const std::filesystem::path path =
		std::filesystem::temp_directory_path() / "mmp_core_bufferfile_test.dat";
	auto writeDat = [&path](const char * text) {
		FILE * f = fopen(path.string().c_str(), "wb");
		if (!f) return false;
		fputs(text, f);
		return fclose(f) == 0;
	};

	SetQuestionHandlers(NULL, ChooseDat);
	gDatPath.clear();
	Check(!OpenDatFile(), "no .dat file chosen, no buffer");

	gDatPath = path.string();
	Check(writeDat(" $DATA\n"), "a .dat file to open");
	int before = NextDescriptor();
	{
		OwnedBufferFile dat = OpenDatFile();
		char line[kMaxLineLength] = "";
		if (dat) dat->GetLine(line);
		Check(std::string(line) == " $DATA", "the chosen .dat file is read");
	}
	Check(NextDescriptor() == before, "the .dat file is closed with its owner");

	Check(writeDat(""), "an empty .dat file");
	before = NextDescriptor();
	bool threw = false;
	try {
		OpenDatFile();
	} catch (const DataError &) {
		threw = true;
	}
	Check(threw, "an empty .dat file is refused");
	Check(NextDescriptor() == before, "the refused .dat file is closed");

	SetQuestionHandlers(NULL, NULL);
	std::filesystem::remove(path);
}

int main(int argc, char ** argv) {
	if (argc != 2) {
		fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml>\n", argv[0]);
		return 2;
	}
	Check(LoadTestPreferences(argv[1]), "default preferences read");
	const char eol = gPreferences->NativeEOLChar() ? '\n' : '\r';

	// Short pieces: appended, a new line only when asked for.
	std::string text = WriteToTemp([](BufferFile & out) {
		out.WriteLine("ab", false);
		out.WriteLine("cd", true);
	});
	Check(text == std::string("abcd") + eol, "short line with newline");

	// A piece that would pass column 80 starts a new line indented by 4.
	const std::string sixty(60, 'x');
	text = WriteToTemp([&](BufferFile & out) {
		out.WriteLine(sixty, false);
		out.WriteLine(sixty, true);
	});
	Check(text == sixty + eol + "    " + sixty + eol, "wrap and indent");

	// SetOutput(false) only counts: PutText, like Write and WriteLine, writes
	// nothing and still reports the length. Output resumes after SetOutput(true).
	long counted = 0;
	text = WriteToTemp([&](BufferFile & out) {
		out.SetOutput(false);
		counted = out.PutText("not written");
		out.SetOutput(true);
		out.PutText("written");
	});
	Check(counted == 11, "PutText reports its length when output is off");
	Check(text == "written", "PutText writes nothing when output is off");

	// The clipboard path measures a size with a zero-length memory buffer and
	// output off; a text write there must not touch the (absent) buffer.
	{
		BufferFile counter(static_cast<char *>(NULL), 0);
		counter.SetOutput(false);
		Check(counter.PutText(std::string(1000, 'c').c_str()) == 1000, "PutText counts into a null buffer");
	}

	// One line longer than the whole buffer is written intact.
	const std::string huge(kBufferSize * 2 + 12345, 'h');
	text = WriteToTemp([&](BufferFile & out) {
		out.WriteLine("head ", false);
		out.WriteLine(huge, true);
		out.WriteLine("tail", true);
	});
	Check(text == "head " + huge + eol + "tail" + eol, "line longer than the buffer");

	// Exactly at and around the buffer size, after text that leaves the buffer nearly full.
	for (long extra : {-11L, -10L, -9L, -1L, 0L, 1L}) {
		const std::string line(kBufferSize + extra, 'e');
		text = WriteToTemp([&](BufferFile & out) {
			out.WriteLine(line, true);
			out.WriteLine(line, true);
		});
		Check(text == line + eol + line + eol, "line of buffer size " + std::string(extra < 0 ? "-" : "+") +
			std::to_string(extra < 0 ? -extra : extra));
	}
	CheckFileMode();
	CheckBlocks();
	CheckOpenDatFile();
	CheckWriteThenRead();
	return gFailures ? 1 : 0;
}
