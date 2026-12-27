/*
 * Recognises the JSON and TOML files of metalquicha, terco and GAMESS
 * (BufferFile::GetFileType). A file extension proves nothing for these, so the content decides.
 */

#ifndef STRUCTUREDFORMATS_H
#define STRUCTUREDFORMATS_H

#include "BFiles.h"

#include <string>

namespace mmp::program {

/// kUnknown for JSON of no program known here, and for text that is not JSON.
TextFileType ClassifyJson(const std::string & text);

/// kUnknown for TOML that is not a terco input.
TextFileType ClassifyToml(const std::string & text);

} // namespace mmp::program

#endif
