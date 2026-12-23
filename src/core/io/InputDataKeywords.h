/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/*	InputDataKeywords.h

	Keyword tables for the GAMESS deck writer. A group lists its keywords in
	deck order; each entry's function decides from the group whether the
	keyword is written and how its value reads. Also how the text setters match
	a keyword. Private to the InputData groups.
*/

#ifndef MMP_INPUTDATAKEYWORDS_H
#define MMP_INPUTDATAKEYWORDS_H

#include "BFiles.h"
#include "StringFormat.h"

#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <string.h>

namespace mmp::deck {

/// True when text is the whole of keyword, ignoring case.
inline bool IsKeyword(std::string_view text, const char * keyword) {
	return text.size() == strlen(keyword) && strncasecmp(text.data(), keyword, text.size()) == 0;
}

/// The text after "NAME=", or nothing when the keyword is left out of the deck.
using Value = std::optional<std::string>;

/// One keyword of a group. Context is what its value is read from.
template <class Context> struct Keyword {
	const char * name;
	Value (*value)(const Context &);
};

inline Value Text(const char * text) { return std::string(text); }
inline Value Int(long number) { return Format("%ld", number); }
/// For the settings where zero means "leave the GAMESS default".
inline Value NonZero(long number) {
	if (number == 0) return std::nullopt;
	return Int(number);
}
/// %g
inline Value Real(double number) { return Format("%g", number); }
/// A keyword written only when a switch is on.
inline Value Flag(bool on, const char * text = ".TRUE.") {
	if (!on) return std::nullopt;
	return Text(text);
}

/// Writes "NAME=value " for every keyword of table that has a value. Each goes
/// to the buffer in one piece, so a line never wraps inside a keyword.
template <class Context, std::size_t N>
void WriteKeywords(BufferFile * File, const Keyword<Context> (&table)[N], const Context & context) {
	for (const Keyword<Context> & keyword : table) {
		if (const Value value = keyword.value(context))
			File->WriteLine(Format("%s=%s ", keyword.name, value->c_str()), false);
	}
}

} // namespace mmp::deck

#endif
