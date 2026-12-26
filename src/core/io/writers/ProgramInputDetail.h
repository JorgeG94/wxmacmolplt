/*
 * What ProgramInput.cpp and the two writers share. Not part of the interface.
 */
#ifndef MMP_PROGRAMINPUTDETAIL_H
#define MMP_PROGRAMINPUTDETAIL_H

#include "ProgramInput.h"

#include <string>
#include <utility>
#include <vector>

namespace mmp::input {

struct Functional {
	bool known = false; ///< in the table below
	bool doubleHybrid = false;
	bool metaGga = false;
	bool rangeSeparated = false;
	bool vv10 = false;
};

/// The family of a functional name, ignoring case, '-' and '_'.
Functional FamilyOf(const std::string & name);

bool IsXtb(InputMethod method);
/// A density-fitted correlation method.
bool IsRi(InputMethod method);
bool IsCoupledCluster(InputMethod method);
/// A wave function method beyond Hartree-Fock.
bool IsCorrelated(InputMethod method);
/// The family of input.functional for Dft, nothing for every other method.
Functional UsedFunctional(const ProgramInput & input);
/// HF, or a density functional.
bool IsScfMethod(InputMethod method);
bool Optimizes(InputTask task);
bool RunsFrequencies(InputTask task);

/// The settings of DL-FIND that differ from the program's defaults, as keys and
/// words of its optimization section. Both programs use the same names.
std::vector<std::pair<const char *, const char *>>
OptimizerKeywords(InputProgram program, const ProgramInput::Optimization & optimization);

/// Lowercase ASCII.
std::string Lowercase(std::string text);

/// The def2 bases replace the core electrons of elements beyond Kr with an
/// effective core potential.
bool UsesEcp(const ProgramInput & input, const InputGeometry & geometry);
/// The largest atomic number of the molecule that is an element; 0 for none.
int HeaviestElement(const InputGeometry & geometry);

/// nullptr when the atomic number has no symbol.
const char * ElementSymbol(int number);

/// Valid UTF-8 on one line, control characters replaced by spaces.
std::string OneLine(const std::string & text);

/// The shortest decimal form, always with a '.' or an exponent; C locale.
std::string FloatText(double value);

class Issues {
public:
	void Block(std::string text) { issues_.push_back({true, std::move(text)}); }
	void Remark(std::string text) { issues_.push_back({false, std::move(text)}); }
	std::vector<InputIssue> Take() { return std::move(issues_); }

private:
	std::vector<InputIssue> issues_;
};

void CheckMqc(const ProgramInput & input, const InputGeometry & geometry, Issues & issues);
void CheckTerco(const ProgramInput & input, const InputGeometry & geometry, Issues & issues);
std::vector<InputFile> WriteMqc(const ProgramInput & input, const InputGeometry & geometry,
								const std::string & stem);
std::vector<InputFile> WriteTerco(const ProgramInput & input, const InputGeometry & geometry,
								  const std::string & stem);

} // namespace mmp::input

#endif
