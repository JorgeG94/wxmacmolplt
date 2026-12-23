/*
 * InputData copies: a copy writes the same deck byte for byte, is deep (changing
 * the copy leaves the original's deck alone), and every group, optional ones
 * included, survives the copy. Run under ASan to check that nothing leaks or is
 * freed twice. Core library only.
 *
 * Usage: core_inputdata_copy_test <MacMolPlt.Prefs.xml> <source directory>
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Prefs.h"
#include "Progress.h"
#include "BFiles.h"
#include "FileReader.h"
#include "InputData.h"
#include "TestPrefs.h"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#ifdef _WIN32
#include <process.h>
#define MMP_GETPID _getpid
#else
#include <unistd.h>
#define MMP_GETPID getpid
#endif

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	if (!ok) {
		std::printf("FAIL: %s\n", what.c_str());
		gFailures++;
	}
}

/// The deck for data written with options, without the version line.
std::string Deck(InputData & options, MoleculeData & data) {
	static unsigned counter = 0;
	std::error_code ec;
	std::filesystem::path path = std::filesystem::temp_directory_path(ec);
	path /= "mmp_inputdata_copy_test_" + std::to_string(MMP_GETPID()) + "_" + std::to_string(counter++) + ".inp";
	if (ec || options.WriteInputFile(path.string(), &data, gPreferences) != 1) {
		std::printf("FAIL: the deck was not written (%s)\n", path.string().c_str());
		gFailures++;
		return std::string();
	}
	std::ifstream in(path, std::ios::binary);
	std::ostringstream text;
	text << in.rdbuf();
	in.close();
	std::filesystem::remove(path, ec);
	const std::string all = text.str();
	const size_t eol = all.find('\n');
	return eol == std::string::npos ? all : all.substr(eol + 1);
}

/// The settings of the DFT, EFP and FMO groups, which the deck does not always show.
std::string ValueGroups(const InputData & options) {
	std::ostringstream text;
	text << options.DFT.GetFunctional() << ' ' << options.DFT.MethodGrid() << ' '
		 << options.DFT.GetAuxFunctions() << ' ' << options.DFT.GetThree() << ' '
		 << options.EFP.UseInternalCoordinates() << ' ' << options.EFP.PolMethodIsDefault() << ' '
		 << options.EFP.GetMaxMOs() << ' ' << options.EFP.GetNumBufferMOs() << ' '
		 << options.EFP.GetMaxBasisFunctions() << ' ' << options.FMO.IsFMOActive() << ' '
		 << options.FMO.GetNumberFragments() << ' ' << options.FMO.UseFragmentINDAT();
	return text.str();
}

/// The copy under test; the one place that names the copy API.
std::unique_ptr<InputData> CopyOf(InputData & original) {
	return std::unique_ptr<InputData>(new InputData(original));
}

bool ReadInput(const std::string & path, MoleculeData & data) {
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	return reader.ReadFile(path) > 0;
}

/// Copies the options of the input, compares the decks, then changes the copy.
void CheckCopy(const std::string & name, MoleculeData & data) {
	InputData * original = data.GetInputData();
	const std::string before = Deck(*original, data);
	const std::string valuesBefore = ValueGroups(*original);
	Check(!before.empty(), name + ": the original writes a deck");

	std::unique_ptr<InputData> copy = CopyOf(*original);
	Check(copy.get() != original, name + ": the copy is a new object");
	Check((copy->Control != nullptr) == (original->Control != nullptr) &&
		  (copy->Guess != nullptr) == (original->Guess != nullptr) &&
		  (copy->SCF != nullptr) == (original->SCF != nullptr) &&
		  (copy->MP2 != nullptr) == (original->MP2 != nullptr) &&
		  (copy->Hessian != nullptr) == (original->Hessian != nullptr) &&
		  (copy->StatPt != nullptr) == (original->StatPt != nullptr),
		  name + ": the same groups are present in the copy");
	Check(copy->Control != original->Control && copy->Data != original->Data &&
		  copy->Basis != original->Basis && copy->System != original->System,
		  name + ": the copy owns its groups");
	Check(ValueGroups(*copy) == valuesBefore, name + ": the copy holds the DFT, EFP and FMO settings");
	const std::string copied = Deck(*copy, data);
	Check(copied == before, name + ": the copy writes the same deck byte for byte");

	// Deep copy: every change is made to the copy only.
	copy->Data->SetTitle("changed in the copy");
	copy->Control->SetCharge(static_cast<short>(original->Control->GetCharge() + 1));
	copy->Control->SetMultiplicity(static_cast<short>(original->Control->GetMultiplicity() + 2));
	copy->Basis->SetBasis(static_cast<short>(original->Basis->GetBasis() == 1 ? 2 : 1));
	if (copy->MP2) copy->MP2->SetNumCoreElectrons(copy->MP2->GetNumCoreElectrons() + 2);
	if (copy->Hessian) copy->Hessian->SetAnalyticMethod(!copy->Hessian->GetAnalyticMethod());
	copy->SCF->SetDirectSCF(!copy->SCF->GetDirectSCF());
	copy->Guess->SetMix(!copy->Guess->GetMix());
	copy->StatPt->SetMaxSteps(static_cast<short>(copy->StatPt->GetMaxSteps() + 7));
	copy->DFT.SetMethodGrid(!copy->DFT.MethodGrid());
	copy->DFT.SetThree(!copy->DFT.GetThree());
	copy->EFP.SetMaxMOs(copy->EFP.GetMaxMOs() + 3);
	copy->EFP.UseInternalCoordinates(!copy->EFP.UseInternalCoordinates());
	copy->FMO.SetNumberFragments(copy->FMO.GetNumberFragments() + 2);
	copy->FMO.UseFragmentINDAT(!copy->FMO.UseFragmentINDAT());
	Check(ValueGroups(*copy) != valuesBefore, name + ": the DFT, EFP and FMO settings of the copy changed");
	Check(ValueGroups(*original) == valuesBefore, name + ": changing the copy leaves the original's DFT, EFP and FMO alone");
	const std::string changed = Deck(*copy, data);
	Check(changed != before, name + ": the changed copy writes another deck");
	Check(Deck(*original, data) == before, name + ": changing the copy leaves the original's deck alone");
	// the copy, destroyed here, must not take anything of the original with it
	copy.reset();
	Check(Deck(*original, data) == before, name + ": destroying the copy leaves the original's deck alone");
}

}	// namespace

int main(int argc, char ** argv) {
	if (argc < 3) {
		std::fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "default preferences did not load\n");
		return 2;
	}
	const std::string source(argv[2]);

	// Inputs: logs with different run types and groups, and a deck.
	const std::vector<std::string> inputs = {
		"tests/golden/inputs/water_rhf.inp",
		"tests/golden/inputs/gamess/exam01.log",
		"tests/golden/inputs/gamess/exam02.log",
		"tests/golden/inputs/gamess/exam05.log",
		"tests/golden/inputs/gamess/exam10.log",
		"tests/golden/inputs/gamess/exam20.log",
		"tests/golden/inputs/gamess/exam30.log",
	};
	for (const std::string & input : inputs) {
		MoleculeData data(nullptr);
		if (!ReadInput(source + "/" + input, data)) {
			std::printf("FAIL: %s was not read\n", input.c_str());
			gFailures++;
			continue;
		}
		CheckCopy(input, data);
	}

	// Every optional group present, with non-default values, so the copy has to carry them.
	{
		MoleculeData data(nullptr);
		Frame * frame = data.GetCurrentFramePtr();
		frame->AddAtom(8, CPoint3D(0.0f, 0.0f, 0.117f));
		frame->AddAtom(1, CPoint3D(0.0f, 0.757f, -0.469f));
		frame->AddAtom(1, CPoint3D(0.0f, -0.757f, -0.469f));
		InputData * options = data.GetInputData();
		options->Control->SetRunType(TypeOfRun::HessianRun);
		options->MP2.reset(new MP2Group);
		options->MP2->SetNumCoreElectrons(2);
		options->MP2->SetMemory(5000000);
		options->Hessian.reset(new HessianGroup);
		options->Hessian->SetAnalyticMethod(false);
		options->Data->SetTitle("all groups");
		options->DFT.SetMethodGrid(true);
		options->DFT.SetAuxFunctions(true);
		options->EFP.SetMaxMOs(11);
		options->EFP.SetNumBufferMOs(5);
		options->EFP.SetMaxBasisFunctions(23);
		options->EFP.UseInternalCoordinates(true);
		options->FMO.FMOActive(true);
		options->FMO.SetNumberFragments(3);
		options->FMO.UseFragmentINDAT(true);
		CheckCopy("water with MP2 and Hessian groups", data);
	}

	// A copy of options without the optional groups keeps them absent.
	{
		InputData bare;
		std::unique_ptr<InputData> copy = CopyOf(bare);
		Check(!copy->MP2 && !copy->Hessian, "absent MP2 and Hessian groups stay absent in a copy");
	}
	// Copy assignment: over an object with other groups present, over itself, and from one with absent groups.
	{
		MoleculeData data(nullptr);
		ReadInput(source + "/tests/golden/inputs/gamess/exam10.log", data);
		InputData * original = data.GetInputData();
		const std::string before = Deck(*original, data);
		InputData target;
		target.MP2.reset(new MP2Group);
		target.Hessian.reset(new HessianGroup);
		target.Data->SetTitle("replaced");
		target = *original;
		Check((target.MP2 != nullptr) == (original->MP2 != nullptr) &&
			  (target.Hessian != nullptr) == (original->Hessian != nullptr),
			  "assignment makes the optional groups match the source");
		Check(target.Control != original->Control && target.Data != original->Data,
			  "assignment copies the groups instead of sharing them");
		Check(Deck(target, data) == before, "the assigned copy writes the same deck byte for byte");
		target.Data->SetTitle("changed after assignment");
		Check(Deck(*original, data) == before, "changing an assigned copy leaves the source alone");
		InputData * alias = &target;
		target = *alias;	// self assignment
		Check(target.Data && std::string(target.Data->GetTitle()) == "changed after assignment",
			  "self assignment keeps the groups");
		InputData bare;
		target = bare;
		Check(!target.MP2 && !target.Hessian, "assigning from options without MP2 and Hessian removes them");
	}
	if (gFailures) {
		std::printf("%d failure(s)\n", gFailures);
		return 1;
	}
	std::printf("all InputData copy checks passed\n");
	return 0;
}
