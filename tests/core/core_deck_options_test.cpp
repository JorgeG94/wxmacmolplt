/*
 * Every option of every GAMESS deck group writer, byte for byte.
 *
 * core/writers pins whole decks for chosen cases. This test drives each
 * group's WriteToFile through its options: every value of every setting on its
 * own, rotations with all settings non-default at once, and a fixed-seed sweep
 * of random combinations, so that a change to a writer's keyword order,
 * spelling, format or write condition shows. Messages the writers send
 * (MessageAlert, LogMessage) are part of the reference.
 *
 * References are tests/core/deck_expected/<group>.txt. They were produced by
 * the hand-written writers at commit 358923e, before the keyword tables.
 *
 * Usage: core_deck_options_test <MacMolPlt.Prefs.xml> <source directory> [--update]
 *
 *   --update  write the references (only for an intended change of the deck;
 *             read the diff and explain every line).
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Prefs.h"
#include "Progress.h"
#include "BFiles.h"
#include "FileReader.h"
#include "InputData.h"
#include "Messages.h"
#include "TestPrefs.h"

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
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

/// Reaches the private data the cases need (MoleculeData befriends it).
class CoreAccess {
public:
	static std::vector<long> & FMOIds(MoleculeData & data) { return data.FMOFragmentIds; }
};

namespace {

bool gUpdate = false;
std::string gExpectedDir;
int gFailures = 0;
std::string gMessages; ///< messages sent while the current section was written

void RecordMessage(MessageLevel, const char * message) {
	gMessages += "[message] ";
	gMessages += message;
	gMessages += "\n";
}

/// What one section writes from: a molecule and its input groups.
struct State {
	MoleculeData * data = nullptr;
	InputData * input = nullptr;
	long electrons = 10;
	std::unique_ptr<MoleculeData> owned;
};

using Apply = std::function<void(State &)>;
struct Value {
	std::string name;
	Apply apply;
};
/// One setting and the non-default values it takes.
struct Setting {
	std::string name;
	std::vector<Value> values;
};
using Settings = std::vector<Setting>;
using Writer = std::function<void(BufferFile *, State &)>;
using Factory = std::function<State()>;

template <class T>
Setting Each(const std::string & name, const std::vector<T> & values,
			 std::function<void(State &, T)> set) {
	Setting s{name, {}};
	for (const T & v : values) {
		std::ostringstream label;
		label << static_cast<double>(v);
		s.values.push_back({label.str(), [set, v](State & state) { set(state, v); }});
	}
	return s;
}

Setting Flag(const std::string & name, std::function<void(State &)> set) {
	return Setting{name, {{"on", std::move(set)}}};
}

std::vector<int> Range(int first, int last) {
	std::vector<int> values;
	for (int i = first; i <= last; i++) values.push_back(i);
	return values;
}

std::unique_ptr<MoleculeData> MakeWater() {
	std::unique_ptr<MoleculeData> data(new MoleculeData(NULL));
	Frame * frame = data->GetCurrentFramePtr();
	frame->AddAtom(8, CPoint3D(0.0f, 0.0f, 0.117f));
	frame->AddAtom(1, CPoint3D(0.0f, 0.757f, -0.469f));
	frame->AddAtom(1, CPoint3D(0.0f, -0.757f, -0.469f));
	data->GetInputData(); // creates the default groups
	return data;
}

State WaterState() {
	State state;
	state.owned = MakeWater();
	state.data = state.owned.get();
	state.input = state.data->GetInputData();
	return state;
}

std::string Capture(const std::function<void(BufferFile *)> & write) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(tmpfile(), fclose);
	if (!file) {
		std::printf("FAIL: no temporary file\n");
		gFailures++;
		return std::string();
	}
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

/// The cases of one group writer.
class Matrix {
public:
	Matrix(Writer writer, Factory factory = WaterState)
		: writer_(std::move(writer)), factory_(std::move(factory)) {}

	void One(const std::string & label, const Apply & apply) {
		State state = factory_();
		apply(state);
		gMessages.clear();
		const std::string text = Capture([&](BufferFile * file) { writer_(file, state); });
		out_ += "!---- " + label + "\n" + (text.empty() ? std::string("(nothing)\n") : text);
		if (!text.empty() && text.back() != '\n') out_ += "\n";
		out_ += gMessages;
	}

	/// base, then each value of each setting on its own, then every setting at once.
	void Singles(const std::string & title, const Apply & base, const Settings & settings) {
		One(title + ": base", base);
		size_t most = 0;
		for (const Setting & s : settings) {
			most = std::max(most, s.values.size());
			for (const Value & v : s.values) {
				One(title + ": " + s.name + "=" + v.name, [&](State & state) {
					base(state);
					v.apply(state);
				});
			}
		}
		for (size_t round = 0; round < most; round++) {
			One(title + ": all settings, round " + std::to_string(round), [&](State & state) {
				base(state);
				for (const Setting & s : settings) s.values[round % s.values.size()].apply(state);
			});
		}
	}

	/// count random combinations (fixed seed, so the same every run). Each
	/// setting is left alone or takes one of its values.
	void Sweep(int count, const Apply & base, const Settings & settings) {
		std::uint32_t seed = 20261222u;
		const auto next = [&seed](std::uint32_t bound) {
			seed = seed * 1664525u + 1013904223u;
			return (seed >> 16) % bound;
		};
		for (int n = 0; n < count; n++) {
			std::vector<const Value *> chosen;
			std::string label = "sweep " + std::to_string(n) + ":";
			for (const Setting & s : settings) {
				if (next(2) == 0) continue;
				const Value & v = s.values[next(static_cast<std::uint32_t>(s.values.size()))];
				chosen.push_back(&v);
				label += " " + s.name + "=" + v.name;
			}
			One(label, [&](State & state) {
				base(state);
				for (const Value * v : chosen) v->apply(state);
			});
		}
	}

	const std::string & Text() const { return out_; }

private:
	Writer writer_;
	Factory factory_;
	std::string out_;
};

void Nothing(State &) {}

void Compare(const std::string & name, const std::string & actual) {
	const std::string path = gExpectedDir + "/" + name;
	if (gUpdate) {
		std::ofstream out(path, std::ios::binary);
		out << actual;
		std::printf("wrote %s (%zu bytes)\n", name.c_str(), actual.size());
		return;
	}
	std::ifstream in(path, std::ios::binary);
	std::ostringstream contents;
	contents << in.rdbuf();
	const std::string expected = contents.str();
	if (in && expected == actual) {
		std::printf("ok  : %s (%zu bytes)\n", name.c_str(), actual.size());
		return;
	}
	gFailures++;
	std::printf("FAIL: %s differs from the reference %s\n", name.c_str(), path.c_str());
	std::istringstream e(expected), a(actual);
	std::string le, la, section;
	for (long line = 1;; line++) {
		const bool moreE = static_cast<bool>(std::getline(e, le));
		const bool moreA = static_cast<bool>(std::getline(a, la));
		if (moreE && le.rfind("!---- ", 0) == 0) section = le;
		if (moreE && moreA && le == la) continue;
		std::printf("  line %ld, in %s\n    expected: |%s|\n    actual  : |%s|\n", line,
					section.c_str(), moreE ? le.c_str() : "<end>", moreA ? la.c_str() : "<end>");
		break;
	}
}

// ---------------------------------------------------------------------------
// Settings shared by several groups

Setting ScfTypes() {
	return Each<int>(
		"scf", Range(1, EnumValue(GAMESS_SCFType::NumGAMESSSCFTypes) - 1),
		[](State & s, int v) { s.input->Control->SetSCFType(static_cast<GAMESS_SCFType>(v)); });
}
Setting RunTypes() {
	// NumGAMESSRunTypes is one past the last run type; the setter rejects it.
	return Each<int>(
		"run", Range(EnumValue(TypeOfRun::Energy), EnumValue(TypeOfRun::NumGAMESSRunTypes)),
		[](State & s, int v) { s.input->Control->SetRunType(static_cast<TypeOfRun>(v)); });
}
Setting MPLevel() {
	return Flag("mp2", [](State & s) { s.input->Control->SetMPLevel(2); });
}
Setting UseDft() {
	return Flag("dft", [](State & s) { s.input->Control->UseDFT(true); });
}
/// Without SFCIS, which core/writers covers: a longer list would reshuffle every rotation.
Setting CITypes() {
	return Each<int>(
		"ci", Range(EnumValue(CIRunType::CI_GUGA), EnumValue(CIRunType::CI_GENCI)),
		[](State & s, int v) { s.input->Control->SetCIType(static_cast<CIRunType>(v)); });
}
Setting CCTypes() {
	return Each<int>(
		"cc", Range(EnumValue(CCRunType::CC_LCCD), EnumValue(CCRunType::NumCCTypes) - 1),
		[](State & s, int v) { s.input->Control->SetCCType(static_cast<CCRunType>(v)); });
}
Setting BasisSets(const std::vector<int> & sets) {
	return Each<int>("basis", sets,
					 [](State & s, int v) { s.input->Basis->SetBasis(static_cast<short>(v)); });
}

Setting BasisSets(const std::vector<GAMESS_BasisSet> & sets) {
	std::vector<int> values;
	for (GAMESS_BasisSet set : sets) values.push_back(EnumValue(set));
	return BasisSets(values);
}

// ---------------------------------------------------------------------------
// $CONTRL

std::string ControlCases() {
	Matrix m([](BufferFile * file, State & s) {
		s.input->Control->WriteToFile(file, s.input, s.electrons);
	});
	Settings settings = {
		ScfTypes(),
		RunTypes(),
		Each<int>("exetyp", {1, 2},
				  [](State & s, int v) { s.input->Control->SetExeType(static_cast<short>(v)); }),
		Setting{"exetext",
				{
					{"RUN", [](State & s) { s.input->Control->SetExeType("RUN"); }},
					{"empty", [](State & s) { s.input->Control->SetExeType(""); }},
					{"OTHER", [](State & s) { s.input->Control->SetExeType("OTHER"); }},
					{"long",
					 [](State & s) { s.input->Control->SetExeType(std::string(90, 'X').c_str()); }},
				}},
		MPLevel(),
		CITypes(),
		CCTypes(),
		UseDft(),
		Flag("gridfree", [](State & s) { s.input->DFT.SetMethodGrid(false); }),
		Each<int>("functional", {1, 9, 13},
				  [](State & s, int v) { s.input->DFT.SetFunctional(static_cast<short>(v)); }),
		Each<int>("maxit", {1, 60},
				  [](State & s, int v) { s.input->Control->SetMaxIt(static_cast<short>(v)); }),
		Each<int>("charge", {1, -2},
				  [](State & s, int v) { s.input->Control->SetCharge(static_cast<short>(v)); }),
		Each<int>(
			"mult", {1, 2, 3},
			[](State & s, int v) { s.input->Control->SetMultiplicity(static_cast<short>(v)); }),
		Each<int>("electrons", {9, 11}, [](State & s, int v) { s.electrons = v; }),
		Each<int>("local", Range(1, EnumValue(GAMESS_Localization::NumGAMESSLocalizations) - 1),
				  [](State & s, int v) {
					  s.input->Control->SetLocal(static_cast<GAMESS_Localization>(v));
				  }),
		Each<int>(
			"friend",
			Range(EnumValue(FriendType::Friend_HONDO), EnumValue(FriendType::NumFriendTypes) - 1),
			[](State & s, int v) { s.input->Control->SetFriend(static_cast<FriendType>(v)); }),
		Flag("molplt", [](State & s) { s.input->Control->SetMolPlot(true); }),
		Flag("pltorb", [](State & s) { s.input->Control->SetPlotOrb(true); }),
		Flag("aimpac", [](State & s) { s.input->Control->SetAIMPAC(true); }),
		Flag("rpac", [](State & s) { s.input->Control->SetRPAC(true); }),
		Flag("spherical", [](State & s) { s.input->Control->UseSphericalHarmonics(true); }),
		Flag("normf", [](State & s) { s.input->Control->SetNormF(true); }),
		Flag("normp", [](State & s) { s.input->Control->SetNormP(true); }),
		BasisSets({GAMESS_BasisSet::GAMESS_BS_STO, GAMESS_BasisSet::GAMESS_BS_CC_PVDZ,
				   GAMESS_BasisSet::GAMESS_BS_APC4, GAMESS_BasisSet::GAMESS_BW_SPK_DZP,
				   GAMESS_BasisSet::GAMESS_BS_SBKJC, GAMESS_BasisSet::GAMESS_BS_HW,
				   GAMESS_BasisSet::GAMESS_BS_MCP_DZP, GAMESS_BasisSet::GAMESS_BS_IMCP_NR2,
				   GAMESS_BasisSet::GAMESS_BS_ZFK3_DK3, GAMESS_BasisSet::GAMESS_BS_MNDO}),
		Each<int>("ecp",
				  Range(EnumValue(GAMESS_BS_ECPotential::GAMESS_BS_ECP_Read),
						EnumValue(GAMESS_BS_ECPotential::NumGAMESSBSECPItems) - 1),
				  [](State & s, int v) { s.input->Basis->SetECPPotential(static_cast<short>(v)); }),
		Each<int>(
			"coord",
			Range(EnumValue(CoordinateType::UniqueCoordType),
				  EnumValue(CoordinateType::ZMTMPCCoordType)),
			[](State & s, int v) { s.input->Data->SetCoordType(static_cast<CoordinateType>(v)); }),
		Flag("bohr", [](State & s) { s.input->Data->SetUnits(true); }),
		Each<int>("nzvar", {3, 30},
				  [](State & s, int v) { s.input->Data->SetNumZVar(static_cast<short>(v)); }),
		Flag("nosym", [](State & s) { s.input->Data->SetUseSym(false); }),
	};
	m.Singles("10 electrons", Nothing, settings);
	m.Singles("9 electrons", [](State & s) { s.electrons = 9; }, settings);
	m.Sweep(500, Nothing, settings);
	m.One("no basis group", [](State & s) { s.input->Basis.reset(); });
	m.One("no data group", [](State & s) { s.input->Data.reset(); });
	return m.Text();
}

// ---------------------------------------------------------------------------
// $SYSTEM

std::string SystemCases() {
	Matrix m([](BufferFile * file, State & s) { s.input->System->WriteToFile(file); });
	const Settings settings = {
		Each<int>("timlim", {0, 1, 100000},
				  [](State & s, int v) { s.input->System->SetTimeLimit(v); }),
		Each<int>("timeunit",
				  Range(EnumValue(TimeUnit::secondUnit), EnumValue(TimeUnit::NumberTimeUnits) - 1),
				  [](State & s, int v) {
					  s.input->System->SetTimeUnits(static_cast<TimeUnit>(v));
					  s.input->System->SetConvertedTime(7.0f);
				  }),
		Each<double>("memory", {0.5, 1.0, 5000000.0},
					 [](State & s, double v) { s.input->System->SetMemory(v); }),
		Each<int>(
			"memunit",
			Range(EnumValue(MemoryUnit::wordsUnit), EnumValue(MemoryUnit::NumberMemoryUnits) - 1),
			[](State & s, int v) {
				s.input->System->SetMemUnits(static_cast<MemoryUnit>(v));
				s.input->System->SetConvertedMem(3.0);
			}),
		Each<double>("memddi", {0.5, 100.0, 12345.0},
					 [](State & s, double v) { s.input->System->SetMemDDI(v); }),
		Each<int>(
			"memddiunit",
			Range(EnumValue(MemoryUnit::wordsUnit), EnumValue(MemoryUnit::NumberMemoryUnits) - 1),
			[](State & s, int v) {
				s.input->System->SetMemDDIUnits(static_cast<MemoryUnit>(v));
				s.input->System->SetConvertedMemDDI(2000.0);
			}),
		Flag("parallel", [](State & s) { s.input->System->SetParallel(true); }),
		Each<int>("kdiag", {1, 2, 3},
				  [](State & s, int v) { s.input->System->SetDiag(static_cast<char>(v)); }),
		Flag("core", [](State & s) { s.input->System->SetCoreFlag(true); }),
		Flag("balance", [](State & s) { s.input->System->SetBalanceType(true); }),
		Flag("xdr", [](State & s) { s.input->System->SetXDR(true); }),
	};
	m.Singles("system", Nothing, settings);
	m.Sweep(300, Nothing, settings);
	return m.Text();
}

// ---------------------------------------------------------------------------
// $BASIS

/// The writer's return value is what WriteInputFile passes to $DATA.
void WriteBasisGroup(BufferFile * file, State & s) {
	const long result = s.input->Basis->WriteToFile(file, s.data);
	gMessages += "returns " + std::to_string(result) + "\n";
}

std::string BasisCases(const std::string & source) {
	Matrix m(WriteBasisGroup);
	const Settings settings = {
		// -1 is accepted by the setter; NumGAMESSBasisSetsItem is one past the end.
		BasisSets(Range(-1, EnumValue(GAMESS_BasisSet::NumGAMESSBasisSetsItem))),
		Each<int>("ngauss", Range(2, 6),
				  [](State & s, int v) { s.input->Basis->SetNumGauss(static_cast<short>(v)); }),
		Each<int>("dfunc", {1, 3},
				  [](State & s, int v) { s.input->Basis->SetNumDFuncs(static_cast<short>(v)); }),
		Each<int>("ffunc", {1, 3},
				  [](State & s, int v) { s.input->Basis->SetNumFFuncs(static_cast<short>(v)); }),
		Each<int>("pfunc", {-1, 1, 3},
				  [](State & s, int v) { s.input->Basis->SetNumPFuncs(static_cast<short>(v)); }),
		Each<int>("polar", Range(1, EnumValue(GAMESS_BS_Polarization::NumGAMESSBSPolarItems) - 1),
				  [](State & s, int v) {
					  s.input->Basis->SetPolar(static_cast<GAMESS_BS_Polarization>(v));
				  }),
		Flag("diffsp", [](State & s) { s.input->Basis->SetDiffuseSP(true); }),
		Flag("diffs", [](State & s) { s.input->Basis->SetDiffuseS(true); }),
		Each<int>("ecp", Range(1, EnumValue(GAMESS_BS_ECPotential::NumGAMESSBSECPItems) - 1),
				  [](State & s, int v) { s.input->Basis->SetECPPotential(static_cast<short>(v)); }),
	};
	m.Singles("basis", Nothing, settings);
	const Apply n31 = [](State & s) {
		s.input->Basis->SetBasis(static_cast<short>(GAMESS_BasisSet::GAMESS_BS_N31));
	};
	m.Singles("N31", n31, Settings(settings.begin() + 1, settings.end()));
	m.Sweep(400, Nothing, settings);

	// A molecule that brings its own basis set: no $BASIS unless one is chosen.
	MoleculeData loaded(NULL);
	Progress progress;
	FileReader reader(&loaded, gPreferences, &progress);
	if (reader.ReadFile(source + "/samples/water.log") <= 0 || !loaded.GetBasisSet()) {
		std::printf("FAIL: samples/water.log gave no basis set\n");
		gFailures++;
		return m.Text();
	}
	Matrix general(WriteBasisGroup, [&loaded] {
		State s = WaterState();
		s.data = &loaded;
		return s;
	});
	general.One("general basis, none chosen", Nothing);
	general.One("general basis, N31 chosen", n31);
	return m.Text() + general.Text();
}

// ---------------------------------------------------------------------------
// $GUESS and $VEC

std::string GuessCases(const std::string & source) {
	const Writer write = [](BufferFile * file, State & s) {
		s.input->Guess->WriteToFile(file, s.input, s.data);
	};
	Matrix m(write);
	const Settings settings = {
		Each<int>("guess",
				  Range(EnumValue(TypeOfGuess::HUCKELGuessType),
						EnumValue(TypeOfGuess::NumberGuessTypes) - 1),
				  [](State & s, int v) { s.input->Guess->SetGuess(static_cast<short>(v)); }),
		Each<int>("norb", {7, 120}, [](State & s, int v) { s.input->Guess->SetNumOrbs(v); }),
		Each<int>("vecsource", {1, 2, 3, 40},
				  [](State & s, int v) { s.input->Guess->SetVecSource(static_cast<short>(v)); }),
		Flag("prtmo", [](State & s) { s.input->Guess->SetPrintMO(true); }),
		Flag("norder", [](State & s) { s.input->Guess->SetNOrder(true); }),
		Flag("mix", [](State & s) { s.input->Guess->SetMix(true); }),
		ScfTypes(),
		Each<int>(
			"mult", {1, 2, 3},
			[](State & s, int v) { s.input->Control->SetMultiplicity(static_cast<short>(v)); }),
	};
	m.Singles("guess", Nothing, settings);
	const Apply uhfMix = [](State & s) {
		s.input->Control->SetSCFType(GAMESS_SCFType::GAMESS_UHF);
		s.input->Guess->SetMix(true);
	};
	m.Singles("UHF with mixing", uhfMix, settings);
	m.Sweep(300, Nothing, settings);

	// With orbitals loaded: the NORB default comes from them.
	MoleculeData loaded(NULL);
	Progress progress;
	FileReader reader(&loaded, gPreferences, &progress);
	if (reader.ReadFile(source + "/samples/water.log") <= 0) {
		std::printf("FAIL: could not read samples/water.log\n");
		gFailures++;
		return m.Text();
	}
	std::unique_ptr<InputData> options;
	Matrix orbitals(write, [&loaded, &options] {
		State s;
		options.reset(new InputData);
		s.data = &loaded;
		s.input = options.get();
		return s;
	});
	// Sources 2 to sets + 1 name an orbital set; anything above falls back to 2.
	const int sets = static_cast<int>(loaded.GetCurrentFramePtr()->GetOrbitalSetVector().size());
	for (int source2 : Range(0, sets + 3)) {
		orbitals.One("MOREAD from orbitals, vecsource " + std::to_string(source2),
					 [source2](State & s) {
						 s.input->Guess->SetGuess(static_cast<short>(TypeOfGuess::MOREADGuessType));
						 s.input->Guess->SetVecSource(static_cast<short>(source2));
					 });
	}
	Matrix vec([](BufferFile * file, State & s) { s.input->Guess->WriteVecGroup(file, s.data); },
			   [&loaded, &options] {
				   State s;
				   options.reset(new InputData);
				   s.data = &loaded;
				   s.input = options.get();
				   return s;
			   });
	vec.One("no MOREAD", Nothing);
	for (int source2 : {1, 2, sets + 2, 40}) {
		vec.One("$VEC of 2 orbitals, vecsource " + std::to_string(source2), [source2](State & s) {
			s.input->Guess->SetGuess(static_cast<short>(TypeOfGuess::MOREADGuessType));
			s.input->Guess->SetVecSource(static_cast<short>(source2));
			s.input->Guess->SetNumOrbs(2);
		});
	}
	return m.Text() + orbitals.Text() + vec.Text();
}

// ---------------------------------------------------------------------------
// $SCF

void SetNpreo(State & state, int size) {
	state.input->SCF->ClearNPREOArray();
	for (int i = 0; i < size; i++) state.input->SCF->AddNPREOValue(i * 11 - 1);
}

/// Sizes 1 and 3 are cases of their own in ScfCases, so that the sweeps keep
/// the values they choose from.
Setting Npreo() {
	Setting s{"npreo", {}};
	for (int size : {2, 4, 5}) {
		s.values.push_back(
			{std::to_string(size), [size](State & state) { SetNpreo(state, size); }});
	}
	return s;
}

std::string ScfCases() {
	Matrix m([](BufferFile * file, State & s) { s.input->SCF->WriteToFile(file, s.input); });
	const Settings settings = {
		ScfTypes(),
		Flag("direct", [](State & s) { s.input->SCF->SetDirectSCF(true); }),
		Flag("fockdiff", [](State & s) { s.input->SCF->SetFockDiff(true); }),
		Flag("nofockdiff", [](State & s) { s.input->SCF->SetFockDiff(false); }),
		Each<int>("nconv", {1, 7},
				  [](State & s, int v) { s.input->SCF->SetConvergance(static_cast<short>(v)); }),
		Flag("diis", [](State & s) { s.input->SCF->SetDIIS(true); }),
		Flag("soscf", [](State & s) { s.input->SCF->SetSOSCF(true); }),
		Flag("extrap", [](State & s) { s.input->SCF->SetExtrapolation(true); }),
		Flag("damp", [](State & s) { s.input->SCF->SetDamp(true); }),
		Flag("shift", [](State & s) { s.input->SCF->SetShift(true); }),
		Flag("rstrct", [](State & s) { s.input->SCF->SetRestriction(true); }),
		Flag("dem", [](State & s) { s.input->SCF->SetDEM(true); }),
		Npreo(),
		Flag("uhfno", [](State & s) { s.input->SCF->SetUHFNO(true); }),
		Each<int>("nco", {3, 123}, [](State & s, int v) { s.input->SCF->SetGVBNumCoreOrbs(v); }),
		Each<int>("npair", {-1, 2}, [](State & s, int v) { s.input->SCF->SetGVBNumPairs(v); }),
		Each<int>("nseto", {1, 3, 40},
				  [](State & s, int v) {
					  s.input->SCF->SetGVBNumOpenShells(v);
					  s.input->SCF->SetGVBNODegValue(0, 2);
					  s.input->SCF->SetGVBNODegValue(v - 1, 5);
				  }),
		Flag("shortno",
			 [](State & s) {
				 s.input->SCF->ClearGVBOpenShellDeg();
				 s.input->SCF->AddGVBOpenShellDeg(4);
			 }),
	};
	m.Singles("default", Nothing, settings);
	const Apply gvb = [](State & s) { s.input->Control->SetSCFType(GAMESS_SCFType::GAMESS_GVB); };
	m.Singles("GVB", gvb, Settings(settings.begin() + 1, settings.end()));
	const Apply direct = [](State & s) { s.input->SCF->SetDirectSCF(true); };
	m.Singles("direct", direct, settings);
	m.Sweep(500, Nothing, settings);
	m.Sweep(100, gvb, Settings(settings.begin() + 1, settings.end()));
	for (int size : {1, 3}) {
		m.One("npreo of " + std::to_string(size), [size](State & s) { SetNpreo(s, size); });
	}
	return m.Text();
}

// ---------------------------------------------------------------------------
// $MP2

std::string MP2Cases() {
	Matrix m([](BufferFile * file, State & s) {
		if (!s.input->MP2) s.input->MP2.reset(new MP2Group);
		s.input->MP2->WriteToFile(file, s.input);
	});
	const auto group = [](State & s) -> MP2Group & {
		if (!s.input->MP2) s.input->MP2.reset(new MP2Group);
		return *s.input->MP2;
	};
	const Settings settings = {
		ScfTypes(),
		RunTypes(),
		Each<int>("nacore", {0, 3}, [group](State & s, int v) { group(s).SetNumCoreElectrons(v); }),
		Each<int>("nword", {1, 5000000}, [group](State & s, int v) { group(s).SetMemory(v); }),
		Each<double>("cutoff", {1.0e-9, 1.5e-20, 2.0},
					 [group](State & s, double v) { group(s).SetIntCutoff(v); }),
		Each<int>("method", {2, 3},
				  [group](State & s, int v) { group(s).SetMethod(static_cast<char>(v)); }),
		Each<int>("aoints", {1, 2},
				  [group](State & s, int v) { group(s).SetAOIntMethod(static_cast<char>(v)); }),
		Flag("lmomp2", [group](State & s) { group(s).SetLMOMP2(true); }),
		Flag("mp2prp", [group](State & s) { group(s).SetMP2Prop(true); }),
		CITypes(),
		CCTypes(),
	};
	m.One("MP level not set", [group](State & s) { group(s).SetLMOMP2(true); });
	const Apply mp2 = [](State & s) { s.input->Control->SetMPLevel(2); };
	m.Singles("mp2", mp2, settings);
	const Apply uhfProp = [group](State & s) {
		s.input->Control->SetMPLevel(2);
		s.input->Control->SetSCFType(GAMESS_SCFType::GAMESS_UHF);
		group(s).SetMP2Prop(true);
	};
	m.Singles("UHF with MP2PRP", uhfProp, settings);
	m.Sweep(400, mp2, settings);
	return m.Text();
}

// ---------------------------------------------------------------------------
// $FORCE

std::string HessianCases() {
	const auto group = [](State & s) -> HessianGroup & {
		if (!s.input->Hessian) s.input->Hessian.reset(new HessianGroup);
		return *s.input->Hessian;
	};
	Matrix m([group](BufferFile * file, State & s) { group(s).WriteToFile(file, s.input); });
	const Settings settings = {
		RunTypes(),
		Flag("hess=calc",
			 [](State & s) {
				 if (s.input->StatPt)
					 s.input->StatPt->SetHessMethod(
						 static_cast<short>(HessUpdateMethod::StatPt_HessUpdateMethod_Calc));
			 }),
		Flag("hssend",
			 [](State & s) {
				 if (s.input->StatPt) s.input->StatPt->SetHessFlag(true);
			 }),
		ScfTypes(),
		MPLevel(),
		UseDft(),
		BasisSets({GAMESS_BasisSet::GAMESS_BS_STO, GAMESS_BasisSet::GAMESS_BS_MNDO,
				   GAMESS_BasisSet::GAMESS_BS_AM1, GAMESS_BasisSet::GAMESS_BS_PM3,
				   GAMESS_BasisSet::GAMESS_BS_RM1}),
		Flag("numeric", [group](State & s) { group(s).SetAnalyticMethod(false); }),
		Flag("nvib2", [group](State & s) { group(s).SetDoubleDiff(true); }),
		Flag("purify", [group](State & s) { group(s).SetPurify(true); }),
		Flag("prtifc", [group](State & s) { group(s).SetPrintFC(true); }),
		Flag("novib", [group](State & s) { group(s).SetVibAnalysis(false); }),
		Each<double>(
			"vibsiz", {0.01, 0.02, 1.0e-7},
			[group](State & s, double v) { group(s).SetDisplacementSize(static_cast<float>(v)); }),
		Each<double>(
			"sclfac", {0.9, 1.0},
			[group](State & s, double v) { group(s).SetFreqScale(static_cast<float>(v)); }),
	};
	m.One("not needed", Nothing);
	const Apply hessian = [](State & s) { s.input->Control->SetRunType(TypeOfRun::HessianRun); };
	m.Singles("hessian run", hessian, settings);
	const Apply numeric = [group](State & s) {
		s.input->Control->SetRunType(TypeOfRun::HessianRun);
		group(s).SetAnalyticMethod(false);
	};
	m.Singles("seminumeric", numeric, settings);
	const Apply optimize = [](State & s) { s.input->Control->SetRunType(TypeOfRun::OptimizeRun); };
	m.Singles("optimize", optimize, settings);
	m.Sweep(400, hessian, settings);
	m.Sweep(200, Nothing, settings);
	m.One("optimize without a StatPt group", [](State & s) {
		s.input->Control->SetRunType(TypeOfRun::OptimizeRun);
		s.input->StatPt.reset();
	});
	return m.Text();
}

// ---------------------------------------------------------------------------
// $STATPT

std::string StatPtCases() {
	Matrix m([](BufferFile * file, State & s) { s.input->StatPt->WriteToFile(file, s.input); });
	const auto real = [](const char * name, const std::vector<double> & values,
						 void (StatPtGroup::*set)(float)) {
		return Each<double>(name, values, [set](State & s, double v) {
			((*s.input->StatPt).*set)(static_cast<float>(v));
		});
	};
	const Settings settings = {
		RunTypes(),
		real("opttol", {0.001, 1.0e-5, 0.000123456}, &StatPtGroup::SetOptConvergance),
		Each<int>("nstep", {1, 50},
				  [](State & s, int v) { s.input->StatPt->SetMaxSteps(static_cast<short>(v)); }),
		// NumberStatPtOptMethods is one past the last method; the setter rejects it.
		Each<int>("method", Range(1, EnumValue(OptMethod::NumberStatPtOptMethods)),
				  [](State & s, int v) { s.input->StatPt->SetMethod(static_cast<short>(v)); }),
		real("dxmax", {0.3, 1.0e-7}, &StatPtGroup::SetInitRadius),
		Flag("notrupd", [](State & s) { s.input->StatPt->SetRadiusUpdate(false); }),
		real("trmax", {0.7}, &StatPtGroup::SetMaxRadius),
		real("trmin", {0.05, 0.050001, 0.2}, &StatPtGroup::SetMinRadius),
		Flag("ifolow", [](State & s) { s.input->StatPt->SetModeFollow(2); }),
		Flag("stpt", [](State & s) { s.input->StatPt->SetStatPoint(true); }),
		real("ststep", {0.01, 0.010001, 0.02}, &StatPtGroup::SetStatJump),
		Each<int>("hess", Range(1, EnumValue(HessUpdateMethod::NumberStatPtHessUpdateMethods) - 1),
				  [](State & s, int v) { s.input->StatPt->SetHessMethod(static_cast<short>(v)); }),
		Each<int>("ihrep", {1, 5},
				  [](State & s, int v) {
					  s.input->StatPt->SetHessRecalcInterval(static_cast<short>(v));
				  }),
		Flag("nprt", [](State & s) { s.input->StatPt->SetAlwaysPrintOrbs(true); }),
		Flag("hssend", [](State & s) { s.input->StatPt->SetHessFlag(true); }),
	};
	m.One("energy run", Nothing);
	const Apply optimize = [](State & s) { s.input->Control->SetRunType(TypeOfRun::OptimizeRun); };
	m.Singles("optimize", optimize, settings);
	const Apply sadpoint = [](State & s) { s.input->Control->SetRunType(TypeOfRun::SadPointRun); };
	m.Singles("saddle point", sadpoint, settings);
	const Apply extras = [](State & s) {
		s.input->Control->SetRunType(TypeOfRun::OptimizeRun);
		s.input->StatPt->SetStatPoint(true);
		s.input->StatPt->SetMaxRadius(0.5f);
		s.input->StatPt->SetInitRadius(0.25f);
	};
	m.Singles("with trust radii and STPT", extras, settings);
	m.Sweep(500, optimize, settings);
	m.Sweep(200, sadpoint, settings);
	return m.Text();
}

// ---------------------------------------------------------------------------
// $DFT and $FMO

std::string DftCases() {
	Matrix m([](BufferFile * file, State & s) { s.input->DFT.WriteToFile(file, s.input); });
	const Settings settings = {
		ScfTypes(),
		UseDft(),
		Flag("gridfree", [](State & s) { s.input->DFT.SetMethodGrid(false); }),
		MPLevel(),
		CITypes(),
		CCTypes(),
		Each<int>("functional", {2, 13},
				  [](State & s, int v) { s.input->DFT.SetFunctional(static_cast<short>(v)); }),
		Flag("aux", [](State & s) { s.input->DFT.SetAuxFunctions(false); }),
		Flag("three", [](State & s) { s.input->DFT.SetThree(true); }),
	};
	const Apply gridfree = [](State & s) {
		s.input->Control->UseDFT(true);
		s.input->DFT.SetMethodGrid(false);
	};
	m.Singles("default", Nothing, settings);
	m.Singles("gridfree DFT", gridfree, settings);
	m.Sweep(200, gridfree, settings);
	return m.Text();
}

std::string FmoCases() {
	Matrix m([](BufferFile * file, State & s) { s.input->FMO.WriteToFile(file, s.data); });
	const auto ids = [](const std::vector<long> & values) {
		return [values](State & s) { CoreAccess::FMOIds(*s.data) = values; };
	};
	std::vector<long> many;
	for (long i = 0; i < 90; i++) many.push_back(1 + (i / 7) % 3 + ((i % 11) == 0 ? 1 : 0));
	std::vector<long> alternating;
	for (long i = 0; i < 60; i++) alternating.push_back(1 + i % 2);
	const Settings settings = {
		Each<int>("nfrag", {0, 1, 2, 4},
				  [](State & s, int v) { s.input->FMO.SetNumberFragments(v); }),
		Flag("byfragment", [](State & s) { s.input->FMO.UseFragmentINDAT(true); }),
		Setting{"ids",
				{
					{"one", ids({1})},
					{"runs", ids({1, 1, 1, 2, 2, 1, 2, 2, 2, 2})},
					{"pairs", ids({2, 2, 1, 1})},
					{"many", ids(many)},
					{"alternating", ids(alternating)},
				}},
	};
	const Apply active = [](State & s) { s.input->FMO.FMOActive(true); };
	m.One("inactive", ids({1, 2, 2}));
	m.Singles("active", active, settings);
	m.Sweep(100, active, settings);
	return m.Text();
}

// ---------------------------------------------------------------------------
// $DATA, $ZMAT, $EFRAG and $FMOXYZ

/// Adds a three atom effective fragment called name.
void AddFragment(MoleculeData & data, const std::string & name, float z) {
	data.AddFragmentName(name);
	const long number = static_cast<long>(data.GetFragmentNames().size());
	Frame * frame = data.GetCurrentFramePtr();
	const CPoint3D positions[4] = {CPoint3D(0.0f, 0.0f, z), CPoint3D(0.0f, 0.757f, z - 0.6f),
								   CPoint3D(0.0f, -0.757f, z - 0.6f),
								   CPoint3D(0.5f, 0.0f, z + 0.5f)};
	const int types[4] = {8, 1, 1, 1};
	for (int i = 0; i < 4; i++) frame->AddAtom(types[i], positions[i])->SetFragmentNumber(number);
}

std::string DataCases(const std::string & source) {
	const Writer write = [](BufferFile * file, State & s) {
		s.input->Data->WriteToFile(file, s.data, gPreferences, 0);
	};
	Matrix m(write);
	const Settings settings = {
		Each<int>(
			"coord",
			{EnumValue(CoordinateType::UniqueCoordType), EnumValue(CoordinateType::HINTCoordType),
			 EnumValue(CoordinateType::CartesianCoordType)},
			[](State & s, int v) { s.input->Data->SetCoordType(static_cast<CoordinateType>(v)); }),
		Each<int>("group",
				  Range(EnumValue(GAMESSPointGroup::GAMESS_C1),
						EnumValue(GAMESSPointGroup::NumberGAMESSPointGroups) - 1),
				  [](State & s, int v) {
					  s.input->Data->SetPointGroup(static_cast<GAMESSPointGroup>(v));
				  }),
		Each<int>(
			"order", {2, 6},
			[](State & s, int v) { s.input->Data->SetPointGroupOrder(static_cast<short>(v)); }),
		Flag("title", [](State & s) { s.input->Data->SetTitle("A title"); }),
		Flag("bohr", [](State & s) { s.input->Data->SetUnits(true); }),
		Flag("nosym", [](State & s) { s.input->Data->SetUseSym(false); }),
		Flag("fmo", [](State & s) { s.input->FMO.FMOActive(true); }),
	};
	m.Singles("water", Nothing, settings);
	m.Sweep(200, Nothing, settings);

	const Apply fragments = [](State & s) {
		AddFragment(*s.data, "H2ORHF", 4.0f);
		AddFragment(*s.data, "H2ODHT", 8.0f);
		AddFragment(*s.data, "UNKNOWN", 12.0f);
		AddFragment(*s.data, "NAMED", 16.0f);
		AddFragment(*s.data, "NAMED", 20.0f);
		// Three header lines, the atoms, and a point of zero charge that ends them.
		s.data->AddEffectiveFragmentDefinition(
			"NAMED", EFrag(" $NAMED\n a fragment\n COORDINATES (BOHR)\nA01O1 0.0 0.0 0.0 16.0 "
						   "8.0\nA02H2 0.0 1.4 1.1 1.0 1.0\n"
						   "A03H3 0.0 -1.4 1.1 1.0 1.0\nBO21 0.0 0.7 0.5 0.0 0.0\n STOP\n $END\n"));
	};
	m.Singles("water with fragments", fragments, settings);
	m.One("only fragments", [](State & s) {
		s.owned.reset(new MoleculeData(NULL));
		s.data = s.owned.get();
		s.input = s.data->GetInputData();
		AddFragment(*s.data, "H2ORHF", 0.0f);
	});

	// The basis set of a log is written after each atom when asked for.
	MoleculeData loaded(NULL);
	Progress progress;
	FileReader reader(&loaded, gPreferences, &progress);
	if (reader.ReadFile(source + "/samples/water.log") <= 0 || !loaded.GetBasisSet()) {
		std::printf("FAIL: samples/water.log gave no basis set\n");
		gFailures++;
		return m.Text();
	}
	std::string basis;
	for (long basisTest : {0L, 1L}) {
		Matrix general(
			[basisTest](BufferFile * file, State & s) {
				s.input->Data->WriteToFile(file, s.data, gPreferences, basisTest);
			},
			[&loaded] {
				State s;
				s.data = &loaded;
				s.input = loaded.GetInputData();
				return s;
			});
		general.One("water.log, general basis " + std::to_string(basisTest), Nothing);
		basis += general.Text();
	}
	return m.Text() + basis;
}

// ---------------------------------------------------------------------------
// Whole decks: which groups are written, and in which order

/// The deck without its first line, which names the program version.
void WriteDeck(BufferFile * file, State & s) {
	static unsigned counter = 0;
	std::error_code ec;
	std::filesystem::path path = std::filesystem::temp_directory_path(ec);
	path /=
		"mmp_deck_test_" + std::to_string(MMP_GETPID()) + "_" + std::to_string(counter++) + ".inp";
	if (ec || s.input->WriteInputFile(path.string(), s.data, gPreferences) != 1) {
		std::printf("FAIL: the deck was not written (%s)\n", path.string().c_str());
		gFailures++;
		return;
	}
	std::ifstream in(path, std::ios::binary);
	std::string line;
	std::getline(in, line);
	std::ostringstream rest;
	rest << in.rdbuf();
	std::filesystem::remove(path, ec);
	const std::string text = rest.str();
	file->Write(text.c_str(), static_cast<long>(text.size()));
}

std::string DeckCases() {
	Matrix m(WriteDeck);
	const Settings settings = {
		Each<int>(
			"scf",
			{EnumValue(GAMESS_SCFType::GAMESS_RHF), EnumValue(GAMESS_SCFType::GAMESS_UHF),
			 EnumValue(GAMESS_SCFType::GAMESS_GVB), EnumValue(GAMESS_SCFType::GAMESS_MCSCF)},
			[](State & s, int v) { s.input->Control->SetSCFType(static_cast<GAMESS_SCFType>(v)); }),
		Each<int>(
			"run",
			{EnumValue(TypeOfRun::Energy), EnumValue(TypeOfRun::HessianRun),
			 EnumValue(TypeOfRun::OptimizeRun), EnumValue(TypeOfRun::SadPointRun),
			 EnumValue(TypeOfRun::G3MP2)},
			[](State & s, int v) { s.input->Control->SetRunType(static_cast<TypeOfRun>(v)); }),
		Flag("mp2",
			 [](State & s) {
				 s.input->Control->SetMPLevel(2);
				 s.input->MP2.reset(new MP2Group);
				 s.input->MP2->SetNumCoreElectrons(1);
			 }),
		Flag("dft",
			 [](State & s) {
				 s.input->Control->UseDFT(true);
				 s.input->DFT.SetMethodGrid(false);
			 }),
		BasisSets({GAMESS_BasisSet::GAMESS_BS_N31, GAMESS_BasisSet::GAMESS_BS_CC_PVDZ,
				   GAMESS_BasisSet::GAMESS_BS_SBKJC}),
		Flag("guess",
			 [](State & s) {
				 s.input->Guess->SetGuess(static_cast<short>(TypeOfGuess::MOREADGuessType));
			 }),
		Flag("scfopts", [](State & s) { s.input->SCF->SetDirectSCF(true); }),
		Flag("system", [](State & s) { s.input->System->SetParallel(true); }),
		Flag("statpt", [](State & s) { s.input->StatPt->SetHessFlag(true); }),
		Flag("hessian", [](State & s) { s.input->Hessian.reset(new HessianGroup); }),
		Flag("fmo",
			 [](State & s) {
				 s.input->FMO.FMOActive(true);
				 s.input->FMO.SetNumberFragments(2);
				 CoreAccess::FMOIds(*s.data) = {1, 2, 2};
			 }),
	};
	m.Singles("deck", Nothing, settings);
	m.Sweep(100, Nothing, settings);
	m.One("no optional groups", [](State & s) {
		s.input->System.reset();
		s.input->Guess.reset();
		s.input->SCF.reset();
		s.input->StatPt.reset();
	});
	return m.Text();
}

} // namespace

int main(int argc, char ** argv) {
	if (argc < 3) {
		std::fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory> [--update]\n",
					 argv[0]);
		return 2;
	}
	for (int i = 3; i < argc; i++) {
		if (std::string(argv[i]) == "--update")
			gUpdate = true;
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
	gExpectedDir = source + "/tests/core/deck_expected";
	SetMessageSink(RecordMessage);

	Compare("control.txt", ControlCases());
	Compare("system.txt", SystemCases());
	Compare("basis.txt", BasisCases(source));
	Compare("guess.txt", GuessCases(source));
	Compare("scf.txt", ScfCases());
	Compare("mp2.txt", MP2Cases());
	Compare("hessian.txt", HessianCases());
	Compare("statpt.txt", StatPtCases());
	Compare("dft.txt", DftCases());
	Compare("fmo.txt", FmoCases());
	Compare("data.txt", DataCases(source));
	Compare("deck.txt", DeckCases());

	std::printf("%d failures\n", gFailures);
	return gFailures == 0 ? 0 : 1;
}
