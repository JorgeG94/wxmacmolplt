/*
 * LineScan.cpp
 */

#include "LineScan.h"

#include <cstdio>
#include <cstring>

namespace mmp {

namespace {

/// The line from column on, or null if it is shorter.
const char * TextAt(const char * line, long column) {
	if (column < 0 || static_cast<std::size_t>(column) > std::strlen(line)) return nullptr;
	return line + column;
}

template <typename T>
std::optional<T> NumberAt(const char * line, long column, const char * format) {
	const char * text = TextAt(line, column);
	T value;
	if (!text || std::sscanf(text, format, &value) != 1) return std::nullopt;
	return value;
}

} // namespace

std::optional<long> LongAt(const char * line, long column) {
	return NumberAt<long>(line, column, "%ld");
}
std::optional<float> FloatAt(const char * line, long column) {
	return NumberAt<float>(line, column, "%f");
}
std::optional<double> DoubleAt(const char * line, long column) {
	return NumberAt<double>(line, column, "%lf");
}

std::optional<std::string> WordAt(const char * line, long column) {
	const char * text = TextAt(line, column);
	if (!text) return std::nullopt;
	const char * const space = " \t\n\v\f\r";
	text += std::strspn(text, space);
	const std::size_t length = std::strcspn(text, space);
	if (length == 0) return std::nullopt;
	return std::string(text, length);
}

} // namespace mmp
