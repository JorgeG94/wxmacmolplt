/*
 * Per-element data the fragmenter's rules are written in terms of. The rules
 * depend on these exact radii, so they are not shared with the viewer's own.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_elements.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#ifndef MMP_FRAGMENTER_ELEMENTS_H
#define MMP_FRAGMENTER_ELEMENTS_H

#include <string>

namespace mmp {
namespace fragmenter {

/// Heaviest element the tables cover.
constexpr int kMaxAtomicNumber = 86;

/// Symbol of element z, or "X" outside the table.
std::string ElementSymbol(int z);

/// Atomic number for a symbol in any letter case; zero when unknown.
int AtomicNumber(const std::string & symbol);

// The functions below require 1 <= z <= kMaxAtomicNumber.

/// Single-bond covalent radius in Angstrom.
double CovalentRadius(int z);
/// Valence electrons of a main-group element; zero where the octet count does not apply.
int ValenceElectrons(int z);
/// Alkali and alkaline-earth metals, which are treated as bare ions and never bonded.
bool IsIonicMetal(int z);
/// Every element whose bonds the rules refuse to reason about.
bool IsMetal(int z);

} // namespace fragmenter
} // namespace mmp

#endif
