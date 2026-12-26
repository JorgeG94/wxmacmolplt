/*
 * LineScan.h
 *
 * Reads one value from a column of a text line, for the file readers. The
 * result says whether there was one, so that a damaged line cannot pass for a
 * good one, and a line shorter than the column has none (a line buffer holds
 * the rest of an earlier line there).
 */
#ifndef MMP_LINESCAN_H
#define MMP_LINESCAN_H

#include <optional>
#include <string>

namespace mmp {

/// The number that starts at column (counted from 0) of the null-terminated line,
/// after any white space; none if the line ends before it or holds something else.
/// The number is read as scanf does, so it may be followed by anything.
[[nodiscard]] std::optional<long> LongAt(const char * line, long column);
[[nodiscard]] std::optional<float> FloatAt(const char * line, long column);
[[nodiscard]] std::optional<double> DoubleAt(const char * line, long column);
/// The characters up to the next white space, likewise; never empty.
[[nodiscard]] std::optional<std::string> WordAt(const char * line, long column);

} // namespace mmp

#endif
