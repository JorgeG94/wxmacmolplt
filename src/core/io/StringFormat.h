/*
 * StringFormat.h
 *
 * printf-style formatting into a std::string, for the code that writes text
 * (GAMESS deck lines) and used to size a fixed char buffer by guesswork.
 */
#ifndef MMP_STRINGFORMAT_H
#define MMP_STRINGFORMAT_H

#include <string>

#if defined(__GNUC__) || defined(__clang__)
#define MMP_PRINTF_LIKE(fmt, args) __attribute__((format(printf, fmt, args)))
#else
#define MMP_PRINTF_LIKE(fmt, args)
#endif

namespace mmp {

/// Format like snprintf, with no length limit. Uses vsnprintf, so the result is
/// byte for byte what sprintf would produce (same locale behaviour). Throws
/// std::runtime_error if the format fails (an encoding error).
std::string Format(const char * fmt, ...) MMP_PRINTF_LIKE(1, 2);

}	// namespace mmp

#endif
