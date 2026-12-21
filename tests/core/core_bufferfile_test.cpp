/*
 * BufferFile::WriteLine: ordinary lines, wrapping, and lines longer than the
 * file buffer (which used to be copied past the end of the buffer).
 *
 * Usage: core_bufferfile_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "Prefs.h"
#include "BFiles.h"

#include <cstdio>
#include <string>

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

int main(int argc, char ** argv) {
	if (argc != 2) {
		fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml>\n", argv[0]);
		return 2;
	}
	Check(InitCorePreferences(argv[1]), "default preferences read");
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
	return gFailures ? 1 : 0;
}
