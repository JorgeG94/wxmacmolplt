/*
 * The base of the core's exception types.
 *
 * Derived from it: the legacy MemoryError, DataError and FileError
 * (GlobalExceptions.h) and the program readers' mmp::program::Error.
 * UserCancel is deliberately not one of them: a cancel is not a failure, and
 * catch (const mmp::Error &) must not stop it.
 */

#ifndef MMP_CORE_ERROR_H
#define MMP_CORE_ERROR_H

#include <stdexcept>
#include <string>

namespace mmp {

/// Reading, writing or calculation failed; what() says why.
class Error : public std::runtime_error {
public:
	explicit Error(const std::string & what) : std::runtime_error(what) {}
};

} // namespace mmp

#endif
