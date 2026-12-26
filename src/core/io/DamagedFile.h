/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Refusing a damaged or cut-off file: every reader stops the whole read with
   a DataError that says what is wrong and where, instead of keeping the part
   it could read. */

#ifndef DAMAGED_FILE_H
#define DAMAGED_FILE_H

#include <string>

class BufferFile;
class Frame;

namespace mmp {

/// Throws the DataError for a line that cannot be read. line is the text of the last line
/// taken from file; the message gives its number, what is wrong with it, and the text.
[[noreturn]] void RefuseLine(BufferFile & file, const char * line, const std::string & what);

/// Reads count atoms in one of the GAMESS formats (see ParseGLogLine) into frame.
/// Throws DataError unless all of them are there.
void ReadGamessAtoms(BufferFile & file, Frame & frame, long count, long type, float & maxSize);

/// Throws DataError unless GAMESS reports, normally or not, that the run in this log ended:
/// a log without that line was cut off, or its run was stopped or is still going.
/// The position in file does not change.
void RequireFinishedGamessLog(BufferFile & file);

} // namespace mmp

#endif
