/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#include "DamagedFile.h"

#include "BFiles.h"
#include "Frame.h"
#include "GlobalExceptions.h"
#include "myFiles.h"

#include <algorithm>
#include <utility>
#include <vector>

namespace {

/// The number of lines in the first bytes of file. Leaves file at its start.
long CountLines(BufferFile & file, FileOffset bytes) {
	file.SetFilePos(0);
	return file.GetNumLines(bytes);
}

/// The start of line as text that can be shown: a damaged file may hold any bytes.
std::string Quoted(const char * line) {
	const std::size_t longest = 80;
	std::string text = line;
	const bool cut = text.size() > longest;
	if (cut) text.resize(longest);
	std::replace_if(text.begin(), text.end(), [](char c) { return c < ' ' || c > '~'; }, ' ');
	return "\"" + text + (cut ? "...\"" : "\"");
}

} // namespace

void mmp::RefuseLine(BufferFile & file, const char * line, const std::string & what) {
	throw DataError("line " + std::to_string(CountLines(file, file.GetFilePos())) + ": " + what +
					": " + (IsBlank(line) ? "the line is empty" : Quoted(line)));
}

void mmp::ReadGamessAtoms(BufferFile & file, Frame & frame, long count, long type,
						  float & maxSize) {
	const long found = ParseGLogLine(&file, &frame, count, type, &maxSize);
	if (found >= count) return;
	//ParseGLogLine stops after the line that is not an atom
	file.BackupnLines(1);
	char line[kMaxLineLength + 1];
	file.GetLine(line);
	RefuseLine(file, line,
			   "atom " + std::to_string(found + 1) + " of " + std::to_string(count) +
				   " cannot be read");
}

void mmp::RequireFinishedGamessLog(BufferFile & file) {
	const FileOffset start = file.GetFilePos();
	const FileOffset end = file.GetFileLength();
	//"EXECUTION OF GAMESS TERMINATED NORMALLY", or "-ABNORMALLY-"; Firefly gives its own name.
	const std::vector<std::pair<std::string, int>> endings = {{"TERMINATED NORMALLY", 0},
															  {"TERMINATED -ABNORMALLY-", 1}};
	//It is near the end, but text of the job script may follow, so look everywhere if need be.
	const FileOffset tail = 65536;
	for (const FileOffset from : {std::max<FileOffset>(end - tail, 0), FileOffset{0}}) {
		file.SetFilePos(from);
		if (file.LocateKeyWord(endings) > -1) {
			file.SetFilePos(start);
			return;
		}
	}
	throw DataError("the log stops at line " + std::to_string(CountLines(file, end)) +
					", before GAMESS reports the end of the run. It was cut off, or the run was "
					"stopped or is still going");
}
