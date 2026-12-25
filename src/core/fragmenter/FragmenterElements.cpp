/*
 * Per-element data: symbols, covalent radii, valence electrons.
 *
 * Translated from metalquicha tools/fragmenter at 47a9918 (frg_elements.f90).
 * Copyright (c) 2025 Jorge Luis Gálvez Vallejo, MIT License (see LICENSE here).
 */

#include "FragmenterElements.h"

#include <cctype>

namespace mmp {
namespace fragmenter {

namespace {

const char * const kSymbols[kMaxAtomicNumber] = {
	"H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",
	"S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
	"Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh",
	"Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
	"Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re",
	"Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn"};

// Single-bond covalent radii of Pyykko and Atsumi, Chem. Eur. J. 15, 186
// (2009), in picometres.
const int kRadiiPm[kMaxAtomicNumber] = {
	32,  46,  133, 102, 85,  75,  71,  63,  64,  67,  155, 139, 126, 116, 111, 103, 99,  96,
	196, 171, 148, 136, 134, 122, 119, 116, 111, 110, 112, 118, 124, 121, 121, 116, 114, 117,
	210, 185, 163, 154, 147, 138, 128, 125, 125, 120, 128, 136, 142, 140, 140, 136, 133, 131,
	232, 196, 180, 163, 176, 174, 173, 172, 168, 169, 168, 167, 166, 165, 164, 170, 162, 152,
	146, 137, 131, 129, 122, 123, 124, 133, 144, 144, 151, 145, 147, 142};

// Valence electrons of the main-group elements the octet count is applied
// to; zero marks an element it is not applied to.
const int kValence[kMaxAtomicNumber] = {
	1, 2, 0, 0, 3, 4, 5, 6, 7, 8, 0, 0, 3, 4, 5, 6, 7, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
	0, 0, 4, 5, 6, 7, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 6, 7, 8, 0, 0, 0, 0,
	0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 7, 8};

std::string Lower(const std::string & text) {
	std::string lower = text;
	for (char & c : lower) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
	return lower;
}

} // namespace

std::string ElementSymbol(int z) {
	if (z < 1 || z > kMaxAtomicNumber) return "X";
	return kSymbols[z - 1];
}

int AtomicNumber(const std::string & symbol) {
	const std::string wanted = Lower(symbol);
	for (int z = 1; z <= kMaxAtomicNumber; ++z) {
		if (Lower(kSymbols[z - 1]) == wanted) return z;
	}
	return 0;
}

double CovalentRadius(int z) { return 0.01 * static_cast<double>(kRadiiPm[z - 1]); }

int ValenceElectrons(int z) { return kValence[z - 1]; }

bool IsIonicMetal(int z) {
	switch (z) {
		case 3:
		case 11:
		case 12:
		case 19:
		case 20:
		case 37:
		case 38:
		case 55:
		case 56:
			return true;
		default:
			return false;
	}
}

bool IsMetal(int z) { return kValence[z - 1] == 0; }

} // namespace fragmenter
} // namespace mmp
