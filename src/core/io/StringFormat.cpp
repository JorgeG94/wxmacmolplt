/*
 * StringFormat.cpp
 */
#include "StringFormat.h"

#include <cstdarg>
#include <cstdio>
#include <stdexcept>
#include <vector>

namespace mmp {

std::string Format(const char * fmt, ...) {
	char small[256];
	va_list args;
	va_start(args, fmt);
	va_list again;
	va_copy(again, args);
	const int needed = std::vsnprintf(small, sizeof(small), fmt, args);
	va_end(args);
	if (needed < 0) {
		va_end(again);
		throw std::runtime_error("Format: vsnprintf failed");
	}
	if (static_cast<size_t>(needed) < sizeof(small)) {
		va_end(again);
		return std::string(small, static_cast<size_t>(needed));
	}
	std::vector<char> big(static_cast<size_t>(needed) + 1);
	std::vsnprintf(big.data(), big.size(), fmt, again);
	va_end(again);
	return std::string(big.data(), static_cast<size_t>(needed));
}

}	// namespace mmp
