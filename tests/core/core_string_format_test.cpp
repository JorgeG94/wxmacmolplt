// Tests for mmp::Format (src/core/io/StringFormat.h).

#include "StringFormat.h"

#include <cstdio>
#include <string>

namespace {

int failures = 0;

void Check(bool ok, const char * what) {
	if (!ok) {
		std::fprintf(stderr, "FAILED: %s\n", what);
		failures++;
	}
}

// Format must match sprintf byte for byte.
template <typename... Args>
void CheckSame(const char * fmt, Args... args) {
	char buffer[1024];
	std::snprintf(buffer, sizeof(buffer), fmt, args...);
	Check(mmp::Format(fmt, args...) == buffer, fmt);
}

}	// namespace

int main() {
	CheckSame("MAXIT=%d ", 30);
	CheckSame("%f", 1.5);
	CheckSame("%12.6f %e %g", 3.14159265358979, 12345.6789, 1e-10);
	CheckSame("%s|%5s|%-5s|", "ab", "cd", "ef");
	CheckSame("%ld %5ld", 123456789L, -42L);
	CheckSame("100%% literal %s", "x");
	Check(mmp::Format("%s", "").empty(), "empty result");

	// Longer than the internal first-try buffer (256) and than the old 133 char lines.
	const std::string longText(1000, 'x');
	const std::string result = mmp::Format("EXETYP=%s ", longText.c_str());
	Check(result.size() == 7 + 1000 + 1, "long string size");
	Check(result == "EXETYP=" + longText + " ", "long string content");
	const std::string exact255 = mmp::Format("%s", std::string(255, 'a').c_str());
	const std::string exact256 = mmp::Format("%s", std::string(256, 'a').c_str());
	const std::string exact257 = mmp::Format("%s", std::string(257, 'a').c_str());
	Check(exact255 == std::string(255, 'a'), "255 chars");
	Check(exact256 == std::string(256, 'a'), "256 chars");
	Check(exact257 == std::string(257, 'a'), "257 chars");

	// Embedded NUL is not possible through %s, so size() equals strlen.
	Check(mmp::Format("%s", "a\0b").size() == 1, "stops at NUL");

	if (failures != 0) return 1;
	std::printf("core_string_format_test: all passed\n");
	return 0;
}
