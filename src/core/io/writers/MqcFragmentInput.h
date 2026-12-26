/*
 * The fragments in metalquicha's input deck. Not part of the interface.
 */
#ifndef MMP_MQCFRAGMENTINPUT_H
#define MMP_MQCFRAGMENTINPUT_H

#include "ProgramInputDetail.h"

#include "nlohmann/json.hpp"

namespace mmp::input {

/// Whether the input asks for the fragments and there are any.
bool IsFragmented(const ProgramInput & input, const InputGeometry & geometry);

/// What metalquicha refuses, or leaves out of its result, with fragments.
void CheckFragments(const ProgramInput & input, const InputGeometry & geometry, Issues & issues);

/// Adds the cut bonds and the fragments to a molecule of the deck.
void AddFragments(const Fragmentation & fragments, nlohmann::ordered_json & molecule);

/// keywords.fragmentation.
nlohmann::ordered_json FragmentationKeywords(const ProgramInput & input,
											 const Fragmentation & fragments);

} // namespace mmp::input

#endif
