// Tests for mmp::LongAt and friends (src/core/io/LineScan.h).

#include "BFiles.h"
#include "LineScan.h"

#include <cstdio>
#include <cstring>

namespace {

int failures = 0;

void Check(bool ok, const char * what) {
	if (!ok) {
		std::fprintf(stderr, "FAILED: %s\n", what);
		failures++;
	}
}

} // namespace

int main() {
	Check(mmp::LongAt("MULT  = 3", 7) == 3L, "a number after white space");
	Check(mmp::LongAt("MULT  =-12abc", 7) == -12L, "a number followed by text");
	Check(!mmp::LongAt("MULT  = x3", 7), "text is not a number");
	Check(!mmp::LongAt("MULT  =   ", 7), "blank is not a number");
	Check(!mmp::LongAt("MULT  =****", 7), "a Fortran overflow is not a number");
	Check(mmp::FloatAt("E 1.5", 1) == 1.5f && !mmp::FloatAt("E ", 1), "a float");
	Check(mmp::DoubleAt("E=-76.0107465155", 2) == -76.0107465155, "a double keeps its digits");
	Check(mmp::WordAt("SCFTYP=RHF     RUNTYP=ENERGY", 7) == std::string("RHF"), "a word");
	Check(!mmp::WordAt("SCFTYP=  \t", 7), "a blank word");

	// A line shorter than the column: the buffer still holds an earlier line there.
	char buffer[32] = "ENERGY=      42";
	std::strcpy(buffer, "SHORT");
	Check(!mmp::LongAt(buffer, 10) && !mmp::WordAt(buffer, 10), "nothing past the end of the line");
	Check(!mmp::LongAt(buffer, 5) && !mmp::LongAt(buffer, -1), "nothing at its end or before it");

	Check(FindKeyWord("  scftyp=RHF", "SCFTYP=", 7) == 2, "a lower case line");
	Check(FindKeyWord("  SCFTYP=RHF", "scftyp=", 7) == 2, "a lower case keyword");
	Check(FindKeyWord("{\\rtf1\\ansi", "\\rtf", 4) == 1, "the start of an RTF file");
	Check(FindKeyWord("aab", "AB", 2) == 1, "a match after a false start");
	Check(FindKeyWord("@[`{", "`{", 2) == 2, "only letters have a case");
	Check(FindKeyWord("SCF", "SCFTYP", 6) == -1 && FindKeyWord("", "A", 1) == -1,
		  "a line shorter than the keyword");

	if (failures) std::fprintf(stderr, "%d failures\n", failures);
	return failures ? 1 : 0;
}
