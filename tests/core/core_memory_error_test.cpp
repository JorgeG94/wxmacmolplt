/*
 * Checks MemoryError: it keeps its message, copying a thrown one keeps the
 * message in each copy, and nothing leaks (run under ASan/LSan to see it).
 *
 * Usage: core_memory_error_test
 */

#include "GlobalExceptions.h"

#include <cstdio>
#include <string>
#include <utility>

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
	} catch (MemoryError e) {	//by value: copies the thrown object
		seen = e.GetMessage();
	}
	Check(seen == "out of room", "a MemoryError caught by value keeps its message");

	MemoryError a("first");
	MemoryError b(a);
	MemoryError c;
	c = b;
	MemoryError d(std::move(a));
	Check(b.GetMessage() == "first" && c.GetMessage() == "first" && d.GetMessage() == "first",
		  "copies and moves keep the message");
	b = MemoryError("second");
	Check(b.GetMessage() == "second" && c.GetMessage() == "first", "assigning to one copy leaves the others alone");

	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
