/*
 * The fragmenter applied to a frame: whether it can be, the call, and what a
 * window needs around it.
 */

#ifndef MMP_FRAMEFRAGMENTER_H
#define MMP_FRAMEFRAGMENTER_H

#include "Fragmenter.h"

#include <optional>
#include <string>
#include <vector>

class Frame;

namespace mmp {

/// Whether the frame has atoms, and only quantum mechanical ones: effective
/// fragment and SIMOMM atoms belong to no fragment.
bool CanFragment(const ::Frame & frame);

/**
 * The fragments of a frame whose coordinates are in Angstrom. Its bonds are
 * not used: the fragmenter finds its own, as metalquicha does. The frame's
 * floats are taken as the decimals an input file would hold, so the fragments
 * are those mqc-fragmenter gives for that file.
 *
 * hydrogenCaps is false only when frozen orbitals close at least one cut:
 * without a cut the fragments suit every expansion.
 *
 * @pre CanFragment
 * @throws FragmenterError
 */
FragmenterResult FragmentFrame(const ::Frame & frame, const FragmenterOptions & options);

/// What the user should know of a result besides the fragments themselves: the
/// kinds of bond cut, bounds that were not met and values that were assumed.
/// Sentences, with fragments numbered from 1.
std::vector<std::string> FragmenterNotes(const FragmenterResult & result);

/// Reads "12:2, 40:-1": for the fragment holding atom 12 (counted from 1) the
/// value 2, and so on. Empty text states nothing; nullopt when it is not of
/// this form.
std::optional<std::vector<StatedValue>> ParseStatedValues(const std::string & text);

} // namespace mmp

#endif
