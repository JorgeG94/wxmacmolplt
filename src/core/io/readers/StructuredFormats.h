/*
 * Recognises the JSON files of metalquicha and terco (BufferFile::GetFileType).
 * A file extension proves nothing for these, so the content decides.
 */

#ifndef STRUCTUREDFORMATS_H
#define STRUCTUREDFORMATS_H

#include "BFiles.h"

#include <string>

namespace mmp::program {

/// kUnknown for JSON of no program known here, and for text that is not JSON.
TextFileType ClassifyJson(const std::string & text);

} // namespace mmp::program

#endif
