/*
 * Writer output, byte for byte. Pins what the core writes so that a change
 * to the writers (stage 3 of docs/core-cleanup-plan.md replaces every
 * sprintf/strcpy in them) can prove the output did not change.
 *
 *  - the GAMESS input deck (InputData::WriteInputFile and every group
 *    writer), built in code from water for every run type, SCF type, basis
 *    set, DFT functional and option combination, and from a GAMESS log for
 *    the $VEC group (RHF and UHF orbitals);
 *  - strings at and past the 133 byte line buffers of the deck writer;
 *  - the MOPAC Z-matrix writers (MOPacInternals::Write*) for ethanol;
 *  - WinPrefs::WriteMMPPrefs -> ReadMMPPrefs -> WriteMMPPrefs.
 *
 * References are tests/core/writer_expected/<case>. They sit next to the
 * test (not under tests/golden/) because they need neither the app nor
 * the golden scripts: the test is core-only and runs in the sanitizer job.
 * The first line of a deck names the program version and is not compared.
 *
 * Usage: core_writer_test <MacMolPlt.Prefs.xml> <source directory> [--update] [--known-broken] [--only=<case>]
 *
 *   --update        write the references (only for an intended change of the
 *                   output; read the diff and explain every line).
 *   --known-broken  also run the cases in kKnownBroken (writer defects not yet
 *                   fixed: they may crash, so they are skipped otherwise). The
 *                   entry goes with the fix of the writer.
 *   --only=<case>   run one case (for example to see the sanitizer report of one
 *                   known-broken case: --known-broken --only=long-exetyp-125.inp).
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Prefs.h"
#include "Progress.h"
#include "BFiles.h"
#include "FileReader.h"
#include "Internals.h"
#include "InputData.h"
#include "TestPrefs.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <set>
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

/// Reaches the private data the cases need (MoleculeData befriends it).
class CoreAccess {
public:
	static std::vector<long> & FMOIds(MoleculeData & data) {return data.FMOFragmentIds;}
};

namespace {

/// Cases whose writer crashes or overflows today. An entry goes with the fix of that
/// writer, and the case then runs like any other. Empty at present.
const std::set<std::string> kKnownBroken = {
};

bool gUpdate = false;
bool gKnownBroken = false;
std::string gOnly;
std::string gExpectedDir;
int gFailures = 0;
int gChecked = 0;

std::string ReadWholeFile(const std::string & path, bool & ok) {
	std::ifstream in(path, std::ios::binary);
	ok = static_cast<bool>(in);
	std::ostringstream text;
	text << in.rdbuf();
	return text.str();
}

std::vector<std::string> SplitLines(const std::string & text) {
	std::vector<std::string> lines;
	std::string line;
	std::istringstream in(text);
	while (std::getline(in, line)) lines.push_back(line);
	return lines;
}

/// A line with its trailing blanks made visible, so a changed space shows.
std::string Visible(const std::string & line) {
	std::string shown = "|" + line + "|";
	return shown;
}

/// Says where two texts first differ.
std::string Describe(const std::string & expected, const std::string & actual) {
	const std::vector<std::string> e = SplitLines(expected);
	const std::vector<std::string> a = SplitLines(actual);
	std::ostringstream out;
	for (size_t i = 0; i < e.size() || i < a.size(); i++) {
		const std::string * le = i < e.size() ? &e[i] : nullptr;
		const std::string * la = i < a.size() ? &a[i] : nullptr;
		if (le && la && *le == *la) continue;
		out << "  first difference at line " << (i + 1) << " (expected " << e.size() << " lines, got "
			<< a.size() << ")\n";
		out << "    expected: " << (le ? Visible(*le) : std::string("<end of text>")) << "\n";
		out << "    actual  : " << (la ? Visible(*la) : std::string("<end of text>")) << "\n";
		return out.str();
	}
	out << "  same lines, different bytes (line ends or the last newline)\n";
	return out.str();
}

void Compare(const std::string & name, const std::string & actual) {
	const std::string path = gExpectedDir + "/" + name;
	gChecked++;
	if (gUpdate) {
		std::ofstream out(path, std::ios::binary);
		out << actual;
		std::printf("wrote %s (%zu bytes)\n", name.c_str(), actual.size());
		return;
	}
	bool ok = false;
	const std::string expected = ReadWholeFile(path, ok);
	if (!ok) {
		std::printf("FAIL: %s: no reference at %s (run with --update)\n", name.c_str(), path.c_str());
		gFailures++;
	} else if (expected != actual) {
		std::printf("FAIL: %s differs from the reference\n%s", name.c_str(), Describe(expected, actual).c_str());
		gFailures++;
	} else {
		std::printf("ok  : %s (%zu bytes)\n", name.c_str(), actual.size());
	}
}

void Check(bool ok, const std::string & what) {
	gChecked++;
	if (!ok) {
		std::printf("FAIL: %s\n", what.c_str());
		gFailures++;
	}
}

/// The enum setters reject a value outside the enum and leave the setting alone
/// (their range checks were always true and accepted anything).
void SetterRangeChecks() {
	InputData input;
	input.Control->SetSCFType(GAMESS_SCFType::GAMESS_UHF);
	input.Control->SetSCFType(
		static_cast<GAMESS_SCFType>(EnumValue(GAMESS_SCFType::NumGAMESSSCFTypes) + 3));
	Check(input.Control->GetSCFType() == GAMESS_SCFType::GAMESS_UHF,
		  "SetSCFType ignores a value past the last type");
	input.Control->SetSCFType(static_cast<GAMESS_SCFType>(GAMESS_SCFType::GAMESS_Invalid_SCFType));
	Check(input.Control->GetSCFType() == GAMESS_SCFType::GAMESS_UHF,
		  "SetSCFType ignores the invalid type");

	input.Data->SetCoordType(CoordinateType::CartesianCoordType);
	Check(input.Data->SetCoordType(
			  static_cast<CoordinateType>(EnumValue(CoordinateType::NumberCoordinateTypes) + 3)) ==
			  CoordinateType::invalidCoordinateType,
		  "SetCoordType reports a value past the last type as invalid");
	Check(input.Data->GetCoordType() == CoordinateType::CartesianCoordType,
		  "SetCoordType ignores a value past the last type");
	Check(input.Data->SetCoordType(static_cast<CoordinateType>(
			  CoordinateType::NumberCoordinateTypes)) == CoordinateType::invalidCoordinateType,
		  "SetCoordType rejects the count of types");
	Check(input.Data->SetCoordType(CoordinateType::invalidCoordinateType) ==
			  CoordinateType::invalidCoordinateType,
		  "SetCoordType rejects the invalid type");
	Check(input.Data->GetCoordType() == CoordinateType::CartesianCoordType,
		  "SetCoordType keeps the type after a rejected value");

	input.Basis->SetPolar(GAMESS_BS_Polarization::GAMESS_BS_Common_Polar);
	input.Basis->SetPolar(static_cast<GAMESS_BS_Polarization>(
		EnumValue(GAMESS_BS_Polarization::NumGAMESSBSPolarItems) + 3));
	Check(input.Basis->GetPolar() == GAMESS_BS_Polarization::GAMESS_BS_Common_Polar,
		  "SetPolar ignores a value past the last type");
	input.Basis->SetPolar(GAMESS_BS_Polarization::GAMESS_BS_Invalid_Polar);
	Check(input.Basis->GetPolar() == GAMESS_BS_Polarization::GAMESS_BS_Common_Polar,
		  "SetPolar ignores the invalid type");
}

/// Runs a case unless it is listed as broken and --known-broken was not given.
void Case(const std::string & name, const std::function<std::string()> & produce) {
	if (!gOnly.empty() && gOnly != name) return;
	if (kKnownBroken.count(name) && !gKnownBroken) {
		std::printf("SKIP: %s (known defect, see kKnownBroken)\n", name.c_str());
		return;
	}
	Compare(name, produce());
}

/// Writes the deck for data to a temporary file and returns it without the
/// first line, which names the program version.
std::string Deck(MoleculeData & data) {
	static unsigned counter = 0;
	std::error_code ec;
	std::filesystem::path path = std::filesystem::temp_directory_path(ec);
	path /= "mmp_writer_test_" + std::to_string(MMP_GETPID()) + "_" + std::to_string(counter++) + ".inp";
	std::string text;
	if (ec || data.GetInputData()->WriteInputFile(path.string(), &data, gPreferences) != 1) {
		std::printf("FAIL: the deck was not written (%s)\n", path.string().c_str());
		gFailures++;
		return text;
	}
	bool ok = false;
	text = ReadWholeFile(path.string(), ok);
	std::filesystem::remove(path, ec);
	const size_t eol = text.find('\n');
	Check(ok && text.rfind("!   File created by MacMolPlt ", 0) == 0 && eol != std::string::npos,
		  "the deck starts with the version line");
	return eol == std::string::npos ? text : text.substr(eol + 1);
}

/// A water molecule made in code: 3 atoms, angstrom coordinates.
std::unique_ptr<MoleculeData> MakeWater() {
	std::unique_ptr<MoleculeData> data(new MoleculeData(NULL));
	Frame * frame = data->GetCurrentFramePtr();
	frame->AddAtom(8, CPoint3D(0.0f, 0.0f, 0.117f));
	frame->AddAtom(1, CPoint3D(0.0f, 0.757f, -0.469f));
	frame->AddAtom(1, CPoint3D(0.0f, -0.757f, -0.469f));
	data->GetInputData();	// creates the default groups
	return data;
}

/// Runs configure on a fresh water molecule and returns the deck.
std::string WaterDeck(const std::function<void(MoleculeData &, InputData &)> & configure) {
	std::unique_ptr<MoleculeData> data = MakeWater();
	configure(*data, *data->GetInputData());
	return Deck(*data);
}

/// Several decks in one reference, each under a "!----" header line.
std::string Section(const std::string & title, const std::string & deck) {
	return "!---- " + title + "\n" + deck;
}

void EnsureHessianGroup(InputData & input) {
	if (!input.Hessian && HessianGroup::IsHessianGroupNeeded(&input)) input.Hessian.reset(new HessianGroup);
}

// ---------------------------------------------------------------------------
// GAMESS deck: run types and groups

std::string RunTypeDecks() {
	std::string all;
	for (int type = EnumValue(TypeOfRun::Energy); type < EnumValue(TypeOfRun::NumGAMESSRunTypes);
		 type++) {
		all += Section(ControlGroup::GetGAMESSRunText(static_cast<TypeOfRun>(type)),
			WaterDeck([type](MoleculeData &, InputData & input) {
				input.Control->SetRunType(static_cast<TypeOfRun>(type));
				EnsureHessianGroup(input);
			}));
	}
	return all;
}

std::string ScfTypeDecks() {
	struct Variant {const char * name; GAMESS_SCFType type; int multiplicity; int charge;};
	const Variant variants[] = {
		{"default RHF closed shell", GAMESS_SCFType::GAMESSDefaultSCFType, 1, 0},
		{"default ROHF for an odd electron count", GAMESS_SCFType::GAMESSDefaultSCFType, 2, 1},
		{"RHF", GAMESS_SCFType::GAMESS_RHF, 1, 0},
		{"UHF triplet cation", GAMESS_SCFType::GAMESS_UHF, 3, 2},
		{"ROHF doublet", GAMESS_SCFType::GAMESS_ROHF, 2, 1},
		{"GVB", GAMESS_SCFType::GAMESS_GVB, 1, 0},
		{"MCSCF", GAMESS_SCFType::GAMESS_MCSCF, 1, 0},
		{"no SCF", GAMESS_SCFType::GAMESS_NO_SCF, 1, 0},
	};
	std::string all;
	for (const Variant & v : variants) {
		all += Section(v.name, WaterDeck([&v](MoleculeData &, InputData & input) {
			input.Control->SetSCFType(v.type);
			input.Control->SetMultiplicity(static_cast<short>(v.multiplicity));
			input.Control->SetCharge(static_cast<short>(v.charge));
			if (v.type == GAMESS_SCFType::GAMESS_GVB) {
				input.SCF->SetGVBNumCoreOrbs(3);
				input.SCF->SetGVBNumPairs(1);
				input.SCF->SetGVBNumOpenShells(1);
				input.SCF->SetGVBNODegValue(0, 2);
			}
		}));
	}
	return all;
}

std::string BasisSetDecks() {
	std::string all;
	for (int basis = EnumValue(GAMESS_BasisSet::GAMESS_BS_None) + 1;
		 basis < EnumValue(GAMESS_BasisSet::NumGAMESSBasisSetsItem); basis++) {
		all += Section(BasisGroup::GAMESSBasisSetToText(static_cast<GAMESS_BasisSet>(basis)),
			WaterDeck([basis](MoleculeData &, InputData & input) {
				input.Basis->SetBasis(static_cast<short>(basis));
			}));
	}
	return all;
}

std::string BasisOptionDecks() {
	std::string all;
	all += Section("N31 with 6 gaussians, d and f functions",
				   WaterDeck([](MoleculeData &, InputData & input) {
					   input.Basis->SetBasis(static_cast<short>(GAMESS_BasisSet::GAMESS_BS_N31));
					   input.Basis->SetNumGauss(6);
					   input.Basis->SetNumDFuncs(2);
					   input.Basis->SetNumFFuncs(1);
					   input.Basis->SetNumPFuncs(1);
				   }));
	all += Section("N311 diffuse s and sp", WaterDeck([](MoleculeData &, InputData & input) {
					   input.Basis->SetBasis(static_cast<short>(GAMESS_BasisSet::GAMESS_BS_N311));
					   input.Basis->SetNumGauss(6);
					   input.Basis->SetDiffuseSP(true);
					   input.Basis->SetDiffuseS(true);
				   }));
	for (int polar = EnumValue(GAMESS_BS_Polarization::GAMESS_BS_Common_Polar);
		 polar < EnumValue(GAMESS_BS_Polarization::NumGAMESSBSPolarItems); polar++) {
		all +=
			Section(std::string("polarization ") +
						BasisGroup::PolarToText(static_cast<GAMESS_BS_Polarization>(polar)),
					WaterDeck([polar](MoleculeData &, InputData & input) {
						input.Basis->SetBasis(static_cast<short>(GAMESS_BasisSet::GAMESS_BS_N31));
						input.Basis->SetNumGauss(6);
						input.Basis->SetNumDFuncs(1);
						input.Basis->SetPolar(static_cast<GAMESS_BS_Polarization>(polar));
					}));
	}
	for (int ecp = EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_None);
		 ecp < EnumValue(GAMESS_BS_ECPotential::NumGAMESSBSECPItems); ecp++) {
		all +=
			Section(std::string("ECP ") +
						BasisGroup::GAMESSECPToText(static_cast<GAMESS_BS_ECPotential>(ecp)),
					WaterDeck([ecp](MoleculeData &, InputData & input) {
						input.Basis->SetBasis(static_cast<short>(GAMESS_BasisSet::GAMESS_BS_SBKJC));
						input.Basis->SetECPPotential(static_cast<short>(ecp));
					}));
	}
	return all;
}

std::string SystemDecks() {
	std::string all;
	all += Section("defaults", WaterDeck([](MoleculeData &, InputData &) {}));
	all += Section("time in hours, memory in megabytes, MEMDDI",
				   WaterDeck([](MoleculeData &, InputData & input) {
					   input.System->SetTimeUnits(TimeUnit::hourUnit);
					   input.System->SetConvertedTime(3.0f);
					   input.System->SetMemUnits(MemoryUnit::megaBytesUnit);
					   input.System->SetConvertedMem(750.0);
					   input.System->SetMemDDIUnits(MemoryUnit::megaBytesUnit);
					   input.System->SetConvertedMemDDI(1500.0);
				   }));
	all += Section("all flags and KDIAG", WaterDeck([](MoleculeData &, InputData & input) {
					   input.System->SetTimeUnits(TimeUnit::dayUnit);
					   input.System->SetConvertedTime(2.0f);
					   input.System->SetMemUnits(MemoryUnit::megaWordsUnit);
					   input.System->SetConvertedMem(100.0);
					   input.System->SetDiag(2);
					   input.System->SetCoreFlag(true);
					   input.System->SetBalanceType(true);
					   input.System->SetXDR(true);
					   input.System->SetParallel(true);
				   }));
	return all;
}

std::string ScfOptionDecks() {
	std::string all;
	all += Section("direct SCF, no Fock difference, UHF natural orbitals",
				   WaterDeck([](MoleculeData &, InputData & input) {
					   input.Control->SetSCFType(GAMESS_SCFType::GAMESS_UHF);
					   input.Control->SetMultiplicity(3);
					   input.SCF->SetDirectSCF(true);
					   input.SCF->SetFockDiff(false);
					   input.SCF->SetUHFNO(true);
					   input.SCF->SetConvergance(7);
				   }));
	all += Section("all convergers", WaterDeck([](MoleculeData &, InputData & input) {
		input.SCF->SetExtrapolation(true);
		input.SCF->SetDamp(true);
		input.SCF->SetShift(true);
		input.SCF->SetRestriction(true);
		input.SCF->SetDIIS(true);
		input.SCF->SetSOSCF(true);
		input.SCF->SetDEM(true);
		input.SCF->SetConvergance(9);
	}));
	return all;
}

std::string CorrelationDecks() {
	std::string all;
	all += Section("MP2 default group", WaterDeck([](MoleculeData &, InputData & input) {
		input.Control->SetMPLevel(2);
		input.MP2.reset(new MP2Group);
	}));
	all += Section("MP2 with options", WaterDeck([](MoleculeData &, InputData & input) {
		input.Control->SetMPLevel(2);
		input.MP2.reset(new MP2Group);
		input.MP2->SetNumCoreElectrons(2);
		input.MP2->SetMemory(5000000);
		input.MP2->SetIntCutoff(1.0e-9);
		input.MP2->SetMethod(3);
		input.MP2->SetAOIntMethod(static_cast<char>(2));
		input.MP2->SetLMOMP2(true);
		input.MP2->SetMP2Prop(true);
	}));
	for (int ci = EnumValue(CIRunType::CI_GUGA); ci < EnumValue(CIRunType::NumCITypes); ci++) {
		all += Section("CI type " + std::to_string(ci), WaterDeck([ci](MoleculeData &, InputData & input) {
			input.Control->SetCIType(static_cast<CIRunType>(ci));
		}));
	}
	for (int cc = EnumValue(CCRunType::CC_LCCD); cc < EnumValue(CCRunType::NumCCTypes); cc++) {
		all += Section(std::string("CC ") + ControlGroup::GetGAMESSCCType(static_cast<CCRunType>(cc)),
			WaterDeck([cc](MoleculeData &, InputData & input) {
				input.Control->SetCCType(static_cast<CCRunType>(cc));
			}));
	}
	return all;
}

std::string DftDecks() {
	std::string all;
	for (int grid = 0; grid < 2; grid++) {
		const int count = grid ? static_cast<int>(DFTFunctionalsGrid::NumberGRIDDFTFuncs)
							   : static_cast<int>(DFTFunctionalsGridFree::NumberDFTGridFreeFuncs);
		for (int functional = 1; functional < count; functional++) {
			all += Section(std::string(grid ? "grid" : "gridfree") + " functional " + std::to_string(functional),
				WaterDeck([grid, functional](MoleculeData &, InputData & input) {
					input.Control->UseDFT(true);
					input.DFT.SetMethodGrid(grid != 0);
					input.DFT.SetFunctional(static_cast<short>(functional));
				}));
		}
	}
	all += Section("DFT with UHF", WaterDeck([](MoleculeData &, InputData & input) {
					   input.Control->SetSCFType(GAMESS_SCFType::GAMESS_UHF);
					   input.Control->SetMultiplicity(3);
					   input.Control->UseDFT(true);
					   input.DFT.SetMethodGrid(false);
					   input.DFT.SetFunctional(
						   static_cast<short>(DFTFunctionalsGridFree::DFT_GridFree_B3LYP));
				   }));
	return all;
}

std::string StatPtDecks() {
	std::string all;
	for (int method = EnumValue(OptMethod::StatPt_OptMethod_NR);
		 method < EnumValue(OptMethod::NumberStatPtOptMethods); method++) {
		all += Section(std::string("optimize with ") +
						   StatPtGroup::GetMethodText(static_cast<OptMethod>(method)),
					   WaterDeck([method](MoleculeData &, InputData & input) {
						   input.Control->SetRunType(TypeOfRun::OptimizeRun);
						   input.StatPt->SetMethod(static_cast<short>(method));
					   }));
	}
	all +=
		Section("saddle point with every option", WaterDeck([](MoleculeData &, InputData & input) {
					input.Control->SetRunType(TypeOfRun::SadPointRun);
					input.StatPt->SetOptConvergance(0.0001f);
					input.StatPt->SetMaxSteps(50);
					input.StatPt->SetInitRadius(0.3f);
					input.StatPt->SetMaxRadius(0.7f);
					input.StatPt->SetMinRadius(0.05f);
					input.StatPt->SetStatJump(0.02f);
					input.StatPt->SetModeFollow(2);
					input.StatPt->SetHessMethod(
						static_cast<short>(HessUpdateMethod::StatPt_HessUpdateMethod_Calc));
					input.StatPt->SetHessRecalcInterval(5);
					input.StatPt->SetRadiusUpdate(true);
					input.StatPt->SetStatPoint(true);
					input.StatPt->SetAlwaysPrintOrbs(true);
					input.StatPt->SetHessFlag(true);
				}));
	for (int update = EnumValue(HessUpdateMethod::StatPt_HessUpdateMethod_Guess);
		 update < EnumValue(HessUpdateMethod::NumberStatPtHessUpdateMethods); update++) {
		all +=
			Section(std::string("optimize, Hessian ") +
						StatPtGroup::GetHessUpdateMethodText(static_cast<HessUpdateMethod>(update)),
					WaterDeck([update](MoleculeData &, InputData & input) {
						input.Control->SetRunType(TypeOfRun::OptimizeRun);
						input.StatPt->SetHessMethod(static_cast<short>(update));
					}));
	}
	return all;
}

std::string HessianDecks() {
	std::string all;
	all += Section("defaults", WaterDeck([](MoleculeData &, InputData & input) {
					   input.Control->SetRunType(TypeOfRun::HessianRun);
					   input.Hessian.reset(new HessianGroup);
				   }));
	all += Section("every option", WaterDeck([](MoleculeData &, InputData & input) {
					   input.Control->SetRunType(TypeOfRun::HessianRun);
					   input.Hessian.reset(new HessianGroup);
					   input.Hessian->SetAnalyticMethod(false);
					   input.Hessian->SetDoubleDiff(true);
					   input.Hessian->SetPurify(true);
					   input.Hessian->SetPrintFC(true);
					   input.Hessian->SetVibAnalysis(true);
					   input.Hessian->SetDisplacementSize(0.02f);
					   input.Hessian->SetFreqScale(0.9f);
				   }));
	return all;
}

std::string GuessDecks() {
	std::string all;
	for (int guess = EnumValue(TypeOfGuess::HUCKELGuessType);
		 guess < EnumValue(TypeOfGuess::NumberGuessTypes); guess++) {
		if (guess == EnumValue(TypeOfGuess::MOREADGuessType))
			continue; // needs a basis set, see GuessMoreadWithoutBasisDeck
		all += Section(std::string("GUESS=") + GuessGroup::ConvertGuessType(guess),
			WaterDeck([guess](MoleculeData &, InputData & input) {
				input.Guess->SetGuess(static_cast<short>(guess));
			}));
	}
	all += Section("PRTMO and mixing for a singlet UHF",
				   WaterDeck([](MoleculeData &, InputData & input) {
					   input.Control->SetSCFType(GAMESS_SCFType::GAMESS_UHF);
					   input.Control->SetMultiplicity(1);
					   input.Guess->SetPrintMO(true);
					   input.Guess->SetMix(true);
				   }));
	return all;
}

/// GUESS=MOREAD for a molecule without a basis set or orbitals: GuessGroup::WriteVecGroup
/// used to call GetNumBasisFuncs on the null BasisSet and crash; it now writes the
/// "You must provide a $VEC group here!" reminder.
std::string GuessMoreadWithoutBasisDeck() {
	return WaterDeck([](MoleculeData &, InputData & input) {
		input.Guess->SetGuess(static_cast<short>(TypeOfGuess::MOREADGuessType));
	});
}

std::string DataDecks() {
	std::string all;
	const CoordinateType coords[] = {CoordinateType::UniqueCoordType, CoordinateType::HINTCoordType,
									 CoordinateType::CartesianCoordType,
									 CoordinateType::ZMTCoordType, CoordinateType::ZMTMPCCoordType};
	for (CoordinateType coord : coords) {
		all += Section(std::string("COORD=") + DataGroup::GetCoordTypeText(coord), WaterDeck([coord](MoleculeData &, InputData & input) {
			input.Data->SetCoordType(coord);
			if (coord == CoordinateType::ZMTCoordType || coord == CoordinateType::ZMTMPCCoordType)
				input.Data->SetNumZVar(3);
		}));
	}
	for (int group = EnumValue(GAMESSPointGroup::GAMESS_C1);
		 group < EnumValue(GAMESSPointGroup::NumberGAMESSPointGroups); group++) {
		all += Section(std::string("point group ") + DataGroup::GetGAMESSPointGroupText(static_cast<GAMESSPointGroup>(group)),
			WaterDeck([group](MoleculeData &, InputData & input) {
				input.Data->SetPointGroup(static_cast<GAMESSPointGroup>(group));
				input.Data->SetPointGroupOrder(3);
			}));
	}
	all += Section("bohr, no symmetry, title", WaterDeck([](MoleculeData &, InputData & input) {
		input.Data->SetUnits(true);
		input.Data->SetUseSym(true);
		input.Data->SetTitle("  A water molecule, in bohr  ");
	}));
	return all;
}

std::string ControlDecks() {
	std::string all;
	all += Section("localization, friend, plot flags",
				   WaterDeck([](MoleculeData &, InputData & input) {
					   input.Control->SetLocal(GAMESS_Localization::GAMESS_BOYS_Localization);
					   input.Control->SetFriend(FriendType::Friend_GAUSSIAN);
					   input.Control->SetMolPlot(true);
					   input.Control->SetPlotOrb(true);
					   input.Control->SetAIMPAC(true);
					   input.Control->SetRPAC(true);
					   input.Control->UseSphericalHarmonics(true);
					   input.Control->SetMaxIt(60);
				   }));
	for (int local = EnumValue(GAMESS_Localization::GAMESS_BOYS_Localization);
		 local < EnumValue(GAMESS_Localization::NumGAMESSLocalizations); local++) {
		all += Section("LOCAL " + std::to_string(local), WaterDeck([local](MoleculeData &, InputData & input) {
			input.Control->SetLocal(static_cast<GAMESS_Localization>(local));
		}));
	}
	for (int friendType = EnumValue(FriendType::Friend_HONDO);
		 friendType < EnumValue(FriendType::NumFriendTypes); friendType++) {
		all += Section("FRIEND " + std::to_string(friendType), WaterDeck([friendType](MoleculeData &, InputData & input) {
			input.Control->SetFriend(static_cast<FriendType>(friendType));
		}));
	}
	all += Section("EXETYP CHECK", WaterDeck([](MoleculeData &, InputData & input) {input.Control->SetExeType(static_cast<short>(1));}));
	all += Section("EXETYP DEBUG", WaterDeck([](MoleculeData &, InputData & input) {input.Control->SetExeType(static_cast<short>(2));}));
	return all;
}

std::string FmoDecks() {
	std::string all;
	all += Section("FMO by atom", WaterDeck([](MoleculeData & data, InputData & input) {
		input.FMO.FMOActive(true);
		input.FMO.SetNumberFragments(2);
		CoreAccess::FMOIds(data) = {1, 2, 2};
	}));
	return all;
}

/// INDAT grouped by fragment. MoleculeData::WriteINDAT reads FMOFragmentIds one past
/// its end for the fragment that holds the last atom (ASan: heap-buffer-overflow), so
/// the text depends on what lies behind the vector. No reference exists until it is fixed.
std::string FmoByFragmentDeck() {
	return WaterDeck([](MoleculeData & data, InputData & input) {
		input.FMO.FMOActive(true);
		input.FMO.SetNumberFragments(2);
		input.FMO.UseFragmentINDAT(true);
		CoreAccess::FMOIds(data) = {1, 1, 2};
	});
}

/// Water plus a second water as an effective fragment (EFRAG group).
std::string EfragDeck() {
	std::unique_ptr<MoleculeData> data = MakeWater();
	Frame * frame = data->GetCurrentFramePtr();
	const CPoint3D positions[3] = {CPoint3D(0.0f, 0.0f, 3.1f), CPoint3D(0.0f, 0.757f, 2.5f), CPoint3D(0.0f, -0.757f, 2.5f)};
	const int types[3] = {8, 1, 1};
	for (int i = 0; i < 3; i++) {
		mpAtom * atom = frame->AddAtom(types[i], positions[i]);
		atom->SetFragmentNumber(1);
	}
	return Deck(*data);
}

// ---------------------------------------------------------------------------
// Long strings

std::string LongTitleDeck(size_t length, short expectedResult) {
	std::unique_ptr<MoleculeData> data = MakeWater();
	const std::string title(length, 'T');
	const short result = data->GetInputData()->Data->SetTitle(title.c_str());
	Check(result == expectedResult, "SetTitle of " + std::to_string(length) + " characters returns " +
		  std::to_string(expectedResult));
	return Deck(*data);
}

std::string LongExeTypeDeck(size_t length) {
	std::unique_ptr<MoleculeData> data = MakeWater();
	const std::string exe(length, 'X');
	data->GetInputData()->Control->SetExeType(exe.c_str());
	return Deck(*data);
}

// ---------------------------------------------------------------------------
// $VEC and a deck from a log

bool ReadInput(const std::string & path, MoleculeData & data) {
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	return reader.ReadFile(path) > 0;
}

std::string VecDeck(const std::string & source, const std::string & input, bool expectUHF) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/" + input, data)) {
		std::printf("FAIL: could not read %s\n", input.c_str());
		gFailures++;
		return std::string();
	}
	Frame * frame = data.GetCurrentFramePtr();
	const auto & orbitals = frame->GetOrbitalSetVector();
	Check(!orbitals.empty(), input + " has orbitals");
	if (!orbitals.empty())
		Check((orbitals[0]->getOrbitalWavefunctionType() == TypeOfWavefunction::UHF) == expectUHF,
			  input + " has the expected wavefunction type");
	InputData * options = data.GetInputData();
	options->Guess->SetGuess(static_cast<short>(TypeOfGuess::MOREADGuessType));
	options->Guess->SetVecSource(2);	// the first orbital set in the file
	const std::string deck = Deck(data);
	Check(deck.find(" $VEC") != std::string::npos, input + ": the deck has a $VEC group");
	return deck;
}

// ---------------------------------------------------------------------------
// MOPAC Z-matrix

std::string Capture(const std::function<void(BufferFile *)> & write) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(tmpfile(), fclose);
	if (!file) return std::string();
	{
		BufferFile buffer(file.get(), true);
		write(&buffer);
	}
	fflush(file.get());
	const long size = ftell(file.get());
	if (size <= 0) return std::string();
	rewind(file.get());
	std::string text(static_cast<size_t>(size), '\0');
	if (fread(&text[0], 1, text.size(), file.get()) != text.size()) return std::string();
	return text;
}

/// Distance of x from the nearest half integer (where printing rounds up or down).
double DistanceFromRoundingBoundary(double x) {
	const double frac = x - std::floor(x);
	return std::fabs(frac - 0.5);
}

/// Reads ethanol.mol and gives it a Z-matrix whose values are not on a rounding
/// boundary. The writers compute every value from the Cartesian coordinates, and
/// those of ethanol.mol give a dihedral of about -121.22805, which prints as ...80
/// or ...81 depending on whether the compiler contracts multiply-adds (arm64 does).
/// So the connectivity comes from GuessInit, the values are set to chosen round
/// numbers (two decimals, a dihedral near 180 moved to 170 so that its sign cannot
/// flip), and the Cartesians are rebuilt from them. The writers then recompute values
/// within float noise of the chosen ones, and this checks that each printed value is
/// at least 1e-3 of its last digit away from a rounding boundary.
bool ReadEthanolWithChosenZMatrix(const std::string & source, MoleculeData & data) {
	if (!ReadInput(source + "/tests/golden/inputs/ethanol.mol", data)) {
		std::printf("FAIL: could not read ethanol.mol\n");
		gFailures++;
		return false;
	}
	data.InitializeInternals();
	Internals * internals = data.GetInternalCoordinates();
	internals->CreateMOPacInternals(3 * data.GetMaximumAtomCount());
	MOPacInternals * zmat = internals->GetMOPacStyle();
	zmat->GuessInit(&data);
	const long natoms = data.GetCurrentFramePtr()->GetNumAtoms();
	for (long atom = 1; atom < natoms; atom++) {
		for (short part = 0; part < std::min<long>(atom, 3); part++) {
			double value = std::round(zmat->GetValue(atom, part) * 100.0) / 100.0;
			if (part == 2 && std::fabs(value) > 179.0) value = std::copysign(170.0, value);
			zmat->SetValue(atom, part, static_cast<float>(value));
		}
	}
	zmat->InternalsToCartesians(&data, gPreferences, 0);
	zmat->CartesiansToInternals(&data);
	for (long atom = 1; atom < natoms; atom++) {
		for (short part = 0; part < std::min<long>(atom, 3); part++) {
			const double digits = (part == 0) ? 1e5 : 1e4;	// %10.5f for a bond, %8.4f for an angle
			const double margin = DistanceFromRoundingBoundary(zmat->GetValue(atom, part) * digits);
			Check(margin >= 1e-3, "Z-matrix value " + std::to_string(atom) + "." + std::to_string(part)
				+ " is away from a rounding boundary");
		}
	}
	return true;
}

std::string ZMatrixOutput(const std::string & source, int style) {
	MoleculeData data(NULL);
	if (!ReadEthanolWithChosenZMatrix(source, data)) return std::string();
	Internals * internals = data.GetInternalCoordinates();
	return Capture([&](BufferFile * file) {
		if (style == 0) internals->WriteCoordinatesToFile(file, &data, gPreferences);
		else if (style == 1) internals->WriteMPCZMatCoordinatesToFile(file, &data, gPreferences);
		else internals->WriteZMATToFile(file);
	});
}

/// MoleculeData::ExportPOV for ethanol (atoms, bonds, optionally the symbol labels).
std::string PovOutput(const std::string & source, bool symbolLabels) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/tests/golden/inputs/ethanol.mol", data)) {
		std::printf("FAIL: could not read ethanol.mol\n");
		gFailures++;
		return std::string();
	}
	Check(data.GetCurrentFramePtr()->GetNumBonds() > 0, "ethanol has bonds for the POV export");
	const bool saved = gPreferences->ShowAtomicSymbolLabels();
	gPreferences->ShowAtomicSymbolLabels(symbolLabels);
	const std::string text = Capture([&](BufferFile * file) {data.ExportPOV(file, gPreferences);});
	gPreferences->ShowAtomicSymbolLabels(saved);
	return text;
}

/// The whole deck with a Z-matrix and a $ZMAT group, for ethanol.
std::string ZMatrixDeck(const std::string & source, CoordinateType coord) {
	MoleculeData data(NULL);
	if (!ReadEthanolWithChosenZMatrix(source, data)) return std::string();
	InputData * options = data.GetInputData();
	options->Data->SetCoordType(coord);
	options->Data->SetNumZVar(3 * data.GetCurrentFramePtr()->GetNumAtoms() - 6);
	return Deck(data);
}

// ---------------------------------------------------------------------------
// Preferences

std::string WritePrefs(const WinPrefs & prefs) {
	static unsigned counter = 0;
	std::error_code ec;
	std::filesystem::path path = std::filesystem::temp_directory_path(ec);
	path /= "mmp_writer_test_" + std::to_string(MMP_GETPID()) + "_" + std::to_string(counter++) + ".prefs.xml";
	prefs.WriteUserPrefs(path.string());
	bool ok = false;
	std::string text = ReadWholeFile(path.string(), ok);
	Check(ok, "the preferences file was written");
	std::filesystem::remove(path, ec);
	return text;
}

/// Reads text back into a copy of the defaults and writes it again.
std::string RewritePrefs(const std::string & text) {
	static unsigned counter = 0;
	std::error_code ec;
	std::filesystem::path path = std::filesystem::temp_directory_path(ec);
	path /= "mmp_writer_test_read_" + std::to_string(MMP_GETPID()) + "_" + std::to_string(counter++) + ".prefs.xml";
	{
		std::ofstream out(path, std::ios::binary);
		out << text;
	}
	WinPrefs readBack;
	readBack = *gPreferences;	// start from the defaults, as the application does
	// ReadUserPrefs returns false even when it read the file (it never sets its result), so
	// the check is the comparison of the second write.
	readBack.ReadUserPrefs(path.string());
	std::filesystem::remove(path, ec);
	return WritePrefs(readBack);
}

void PrefsCase(const std::string & name, const WinPrefs & prefs) {
	const std::string first = WritePrefs(prefs);
	const std::string second = RewritePrefs(first);
	Check(first == second, name + ": write, read, write gives the same bytes\n" + Describe(first, second));
	Compare(name, first);
}

/// Elements the reader does not know are skipped: they used to be switched on without
/// being matched (and the energy plot colors written through an unset pointer).
void PrefsUnknownElements() {
	const std::string text =
		"<?xml version=\"1.0\" encoding=\"UTF-8\" ?>\n"
		"<MacMolPltPreferences>\n"
		"<NotAPreferenceGroup red=\"0.5\" green=\"0.5\" blue=\"0.5\"></NotAPreferenceGroup>\n"
		"<MoleculeDisplayPreferences AnimationDelay=\"33\">\n"
		"<NotADisplayElement red=\"0.5\" green=\"0.5\" blue=\"0.5\"></NotADisplayElement>\n"
		"</MoleculeDisplayPreferences>\n"
		"<EnergyWindowPreferences y1Zero=\"2\">\n"
		"<NotAnEnergyColor red=\"0.5\" green=\"0.5\" blue=\"0.5\"></NotAnEnergyColor>\n"
		"<MPColor red=\"0.25\" green=\"0.25\" blue=\"0.25\"></MPColor>\n"
		"</EnergyWindowPreferences>\n"
		"</MacMolPltPreferences>\n";
	std::error_code ec;
	std::filesystem::path path = std::filesystem::temp_directory_path(ec) /
		("mmp_writer_test_unknown_" + std::to_string(MMP_GETPID()) + ".prefs.xml");
	{
		std::ofstream out(path, std::ios::binary);
		out << text;
	}
	WinPrefs prefs;
	prefs = *gPreferences;
	prefs.ReadUserPrefs(path.string());
	std::filesystem::remove(path, ec);
	const EnergyOptions * energy = prefs.GetEnergyOptions();
	const EnergyOptions * defaults = gPreferences->GetEnergyOptions();
	Check(energy->GetY1Zero() == 2.0f, "the energy plot options after an unknown element are still read");
	Check(energy->GetMPColorPtr()->red != defaults->GetMPColorPtr()->red, "a known color after an unknown element is applied");
	Check(energy->GetTEColorPtr()->red == defaults->GetTEColorPtr()->red
		&& energy->GetTEColorPtr()->green == defaults->GetTEColorPtr()->green
		&& energy->GetTEColorPtr()->blue == defaults->GetTEColorPtr()->blue, "an unknown element changes no energy plot color");
}

WinPrefs ChangedPrefs() {
	WinPrefs prefs;
	prefs = *gPreferences;
	RGBColor color;
	color.red = 1000; color.green = 20000; color.blue = 65000;
	prefs.SetAtomColor(5, color);
	prefs.SetAtomColor(0, color);
	color.red = 65535; color.green = 0; color.blue = 32768;
	prefs.SetBondColor(1, color);
	prefs.SetBackgroundColorLoc(color);
	color.red = 0; color.green = 40000; color.blue = 100;
	prefs.SetVectorColor(color);
	*prefs.GetGradientColorLoc() = color;
	prefs.SetAtomSize(0, 123);
	prefs.SetAtomSize(7, 77);
	prefs.SetAtomLabel(0, std::string("Hx"));
	prefs.SetAtomMass(0, 2.5f);
	prefs.SetQD3DBondWidth(0.07f);
	prefs.SetQD3DAtomQuality(17);
	prefs.SetAtomScale(0.012f);
	prefs.SetGLFOV(42.0f);
	prefs.SetVectorScale(1.5f);
	prefs.SetGradientScale(55.0f);
	prefs.SetAnimateTime(33);
	prefs.SetAnimationSpeed(7);
	prefs.SetMaxBondLength(2.75f);
	prefs.SetAutoBondScale(0.011f);
	prefs.SetAtomLabelSize(2.5f);
	prefs.SetAnnotationLabelSize(1.25f);
	prefs.SetDRCSkip(4);
	prefs.SetLineWidth(3);
	prefs.SetShaderMode(2);
	prefs.SetToolbarShown(!prefs.ToolbarShown());
	prefs.SetStereoOffset(9);
	prefs.SetAutoRotationVector(3, -2, 1);
	prefs.SetPrompt4Save(!prefs.GetPrompt4Save());
	prefs.SetShowAngles(!prefs.GetShowAngles());
	prefs.UseStereo(!prefs.UseStereo());
	prefs.ColorBondHalves(!prefs.ColorBondHalves());
	prefs.DrawWireFrame(!prefs.DrawWireFrame());
	prefs.OutLineBonds(!prefs.OutLineBonds());
	prefs.CylindersForLines(!prefs.CylindersForLines());
	prefs.AllowHydrogenBonds(!prefs.AllowHydrogenBonds());
	prefs.DetermineBondOrder(!prefs.DetermineBondOrder());
	prefs.ShowAtomicSymbolLabels(!prefs.ShowAtomicSymbolLabels());
	prefs.ShowAtomNumberLabels(!prefs.ShowAtomNumberLabels());
	prefs.ShowSymmetryOperators(!prefs.ShowSymmetryOperators());
	prefs.DisplayGradient(!prefs.DisplayGradient());
	prefs.InvertGradient(!prefs.InvertGradient());
	prefs.EnableAutoRotation(!prefs.AutoRotationEnabled());
	prefs.SetAutoBond(!prefs.GetAutoBond());
	prefs.SetHHBondFlag(!prefs.GetHHBondFlag());
	prefs.SetCenterOnPage(!prefs.GetCenterOnPage());
	prefs.SetFitToPage(!prefs.GetFitToPage());
	prefs.SetFramePage(!prefs.GetFramePage());
	prefs.NativeEOLChar(!prefs.NativeEOLChar());
	prefs.ShowEFPWireFrame(!prefs.ShowEFPWireFrame());
	return prefs;
}

/// The preference dialog restores one group at a time from the factory defaults.
void RestoreDefaults() {
	WinPrefs defaults = ChangedPrefs();
	defaults.SetQD3DLineWidth(0.1f);
	defaults.CylindersForLines(false);
	WinPrefs current = *gPreferences;
	current.DisplayGradient(!defaults.DisplayGradient());
	current.InvertGradient(!defaults.InvertGradient());

	WinPrefs prefs = *gPreferences;
	prefs.ReadQD3DDefaults(defaults);
	int x, y, z;
	prefs.GetAutoRotationVector(x, y, z);
	Check(x == 3 && y == -2 && z == 1, "the rotation speeds are restored");
	Check(!prefs.CylindersForLines() && !defaults.CylindersForLines(),
		  "cylinders for lines is restored and the source kept");
	prefs.CylindersForLines(true);
	Check(prefs.GetQD3DLineWidth() == 0.1f, "the line width is restored while cylinders are off");

	prefs.ReadBondDefaults(defaults, current);
	Check(prefs.GetBondColorLoc(1)->blue == defaults.GetBondColorLoc(1)->blue,
		  "bond colors come from the defaults");
	Check(prefs.DisplayGradient() == current.DisplayGradient() &&
			  prefs.InvertGradient() == current.InvertGradient(),
		  "the gradient flags come from the preferences in use");

	prefs.resetAllDefaults(defaults, current);
	Check(prefs.GetAtomSize(0) == defaults.GetAtomSize(0) && prefs.GetAtomLabel(0) == "Hx" &&
			  prefs.GetDRCSkip() == defaults.GetDRCSkip() &&
			  prefs.GetStereoOffset() == defaults.GetStereoOffset(),
		  "reset all restores the groups");
}

}  // namespace

int main(int argc, char ** argv) {
	if (argc < 3) {
		std::fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory> [--update] [--known-broken] [--only=<case>]\n", argv[0]);
		return 2;
	}
	for (int i = 3; i < argc; i++) {
		if (std::string(argv[i]) == "--update") gUpdate = true;
		else if (std::string(argv[i]) == "--known-broken") gKnownBroken = true;
		else if (std::string(argv[i]).rfind("--only=", 0) == 0) gOnly = std::string(argv[i]).substr(7);
		else {
			std::fprintf(stderr, "unknown option %s\n", argv[i]);
			return 2;
		}
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "default preferences did not load\n");
		return 2;
	}
	const std::string source(argv[2]);
	gExpectedDir = source + "/tests/core/writer_expected";

	// GAMESS deck
	Case("runtypes.inp", RunTypeDecks);
	Case("scf-types.inp", ScfTypeDecks);
	Case("basis-sets.inp", BasisSetDecks);
	Case("basis-options.inp", BasisOptionDecks);
	Case("system.inp", SystemDecks);
	Case("scf-options.inp", ScfOptionDecks);
	Case("correlation.inp", CorrelationDecks);
	Case("dft.inp", DftDecks);
	Case("statpt.inp", StatPtDecks);
	Case("hessian.inp", HessianDecks);
	Case("guess.inp", GuessDecks);
	Case("guess-moread-without-basis.inp", GuessMoreadWithoutBasisDeck);
	Case("data.inp", DataDecks);
	Case("control.inp", ControlDecks);
	Case("fmo.inp", FmoDecks);
	Case("fmo-by-fragment.inp", FmoByFragmentDeck);
	Case("efrag.inp", EfragDeck);

	// Long strings: the title is limited to 132 characters by SetTitle, EXETYP is not limited.
	Case("long-title-132.inp", [] {return LongTitleDeck(132, 132);});
	Case("long-title-133.inp", [] {return LongTitleDeck(133, -1);});
	Case("long-title-255.inp", [] {return LongTitleDeck(255, -1);});
	Case("long-exetyp-124.inp", [] {return LongExeTypeDeck(124);});
	Case("long-exetyp-125.inp", [] {return LongExeTypeDeck(125);});
	Case("long-exetyp-255.inp", [] {return LongExeTypeDeck(255);});

	// $VEC
	Case("vec-rhf.inp", [&] {return VecDeck(source, "samples/water.log", false);});
	Case("vec-uhf.inp", [&] {return VecDeck(source, "tests/golden/inputs/gamess/exam02.log", true);});

	// MOPAC Z-matrix
	Case("zmat-coordinates.txt", [&] {return ZMatrixOutput(source, 0);});
	Case("zmat-mpc-coordinates.txt", [&] {return ZMatrixOutput(source, 1);});
	Case("zmat-group.txt", [&] {return ZMatrixOutput(source, 2);});
	Case("zmat-deck.inp", [&] { return ZMatrixDeck(source, CoordinateType::ZMTCoordType); });
	Case("zmat-mpc-deck.inp", [&] { return ZMatrixDeck(source, CoordinateType::ZMTMPCCoordType); });

	// POV-Ray export
	Case("pov-export.pov", [&] {return PovOutput(source, false);});
	Case("pov-export-labels.pov", [&] {return PovOutput(source, true);});

	// Preferences
	PrefsCase("prefs-default.xml", *gPreferences);
	PrefsCase("prefs-changed.xml", ChangedPrefs());

	PrefsUnknownElements();
	RestoreDefaults();
	SetterRangeChecks();

	std::printf("%d checks, %d failures\n", gChecked, gFailures);
	return gFailures == 0 ? 0 : 1;
}
