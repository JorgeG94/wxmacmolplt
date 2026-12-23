/*
 * Checks the core's exception hierarchy (CoreError.h) and MemoryError: it keeps its message, copying a thrown one keeps the
 * message in each copy, and nothing leaks (run under ASan/LSan to see it).
 *
 * Usage: core_memory_error_test
 */

#include "GlobalExceptions.h"

#include <cstdio>
#include <string>
#include <type_traits>
#include <utility>

static_assert(std::is_base_of_v<std::runtime_error, mmp::Error>);
static_assert(std::is_base_of_v<mmp::Error, MemoryError>);
static_assert(std::is_base_of_v<mmp::Error, DataError>);
static_assert(std::is_base_of_v<mmp::Error, FileError>);
static_assert(!std::is_base_of_v<std::exception, UserCancel>, "a cancel is not an error");

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

int main() {
	MemoryError none;
	Check(none.GetMessage().empty(), "a default MemoryError has an empty message");
	MemoryError nullMessage(nullptr);
	Check(nullMessage.GetMessage().empty(), "a null message is an empty message");

	std::string seen;
	try {
		throw MemoryError("out of room");
	} catch (const MemoryError & e) {
		const MemoryError copy(e); //copies the thrown object
		seen = copy.GetMessage();
	}
	Check(seen == "out of room", "a copy of a caught MemoryError keeps its message");

	MemoryError a("first");
	MemoryError b(a);
	MemoryError c;
	c = b;
	MemoryError d(std::move(a));
	Check(b.GetMessage() == "first" && c.GetMessage() == "first" && d.GetMessage() == "first",
		  "copies and moves keep the message");
	b = MemoryError("second");
	Check(b.GetMessage() == "second" && c.GetMessage() == "first", "assigning to one copy leaves the others alone");

	Check(std::string(none.what()) == "out of memory" && std::string(b.what()) == "second",
		  "MemoryError::what() is the message, with a default");
	Check(!std::string(DataError().what()).empty(), "DataError has a message");
	Check(std::string(FileError(eofErr).what()) == "unexpected end of file" &&
			  FileError(eofErr).Error == eofErr,
		  "FileError keeps its code and says end of file");
	Check(std::string(FileError(5, "disk full").what()) == "disk full",
		  "FileError takes a message");

	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
