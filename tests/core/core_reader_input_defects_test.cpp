/*
 * Reads small, hand-damaged inputs whose defects the whole-file harness
 * (core_reader_errors_test) does not reach, and checks what the reader does
 * with them: a damaged atom, point or count refuses the file and names the
 * line, a field that fails to parse must not leak an uninitialised or stale
 * value into the result, and an inconsistent basis set must not index
 * past the atom list (run under AddressSanitizer for the overruns).
 *
 * The DRC case only shows under a build that fills automatic variables with
 * a pattern (-ftrivial-auto-var-init=pattern) or under MemorySanitizer or
 * Valgrind; elsewhere the old value happens to be a time that is skipped
 * anyway.
 *
 * Usage: core_reader_input_defects_test <MacMolPlt.Prefs.xml> <source directory>
 */

#include "Globals.h"
#include "BFiles.h"
#include "ExportWriters.h"
#include "FileReader.h"
#include "GlobalExceptions.h"
#include "Log.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "MyTypes.h"
#include "BasisSet.h"
#include "Gradient.h"
#include "InputData.h"
#include "Internals.h"
#include "Prefs.h"
#include "Progress.h"
#include "TestPrefs.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, std::string what) {
	std::replace(what.begin(), what.end(), '\n', '|'); // one line per check
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	std::fflush(stdout);	// a sanitizer abort must not swallow the results so far
	if (!ok) gFailures++;
}

static std::string ReadText(const std::string & path) {
	std::ifstream in(path, std::ios::binary);
	return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

/// Replaces the first occurrence of from in text; returns false if absent.
static bool Replace(std::string & text, const std::string & from, const std::string & to) {
	const size_t at = text.find(from);
	if (at == std::string::npos) return false;
	text.replace(at, from.size(), to);
	return true;
}

/// The buffer holds exactly the text, so a read past its end is a heap
/// overflow that AddressSanitizer reports.
struct TextBuffer {
	std::unique_ptr<char[]> bytes;
	BufferFile file;
	explicit TextBuffer(const std::string & text)
		: bytes(new char[text.size()]), file((std::memcpy(bytes.get(), text.data(), text.size()), bytes.get()),
											 static_cast<long>(text.size())) {}
};

class CoreAccess {
public:
	static std::vector<long> IRCPoints(MoleculeData & data) {
		std::vector<long> points;
		for (long i = 0; i < data.GetNumFrames(); i++) points.push_back(data.GetFrame(i)->IRCPt);
		return points;
	}
	static const std::vector<std::string> & FragmentNames(const MoleculeData & data) {
		return data.FragmentNames;
	}
	static bool RotationIsIdentity(const MoleculeData & data) {
		for (int i = 0; i < 4; i++) {
			for (int j = 0; j < 4; j++) {
				if (data.TotalRotation[i][j] != (i == j ? 1.0f : 0.0f)) return false;
			}
		}
		return true;
	}
	static size_t FragmentDefinitions(const MoleculeData & data) { return data.efrags.size(); }
	static const GradientData * Gradient(const MoleculeData & data) {
		return data.GetFrame(0)->Gradient.get();
	}
};

struct ReadResult {
	long status = -1;
	std::vector<long> irc;	// IRCPt of each frame, in order
	long atoms = 0;         // of the current frame
	std::string why;        // the reason, when the file is refused
};

/// The status of a file refused with a DataError.
const long kRefused = -3;

static ReadResult ReadAs(const std::string & text, TextFileType type) {
	ReadResult result;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	TextBuffer buffer(text);
	try {
		result.status = reader.Read(&buffer.file, type);
	} catch (const DataError & e) {
		result.status = kRefused;
		result.why = e.what();
	} catch (...) {
		result.status = -2;
	}
	result.irc = CoreAccess::IRCPoints(data);
	result.atoms = data.GetCurrentFramePtr()->GetNumAtoms();
	return result;
}

/// The file is refused, with a reason that contains why.
static void CheckRefused(const ReadResult & r, const std::string & why, const std::string & what) {
	Check(r.status == kRefused && r.why.find(why) != std::string::npos,
		  what + " (status " + std::to_string(r.status) + ": " + r.why + ")");
}

static void Show(const char * what, const ReadResult & r) {
	std::printf("      %s: status %ld, IRCPt:", what, r.status);
	for (long p : r.irc) std::printf(" %ld", p);
	std::printf("\n");
}

static void CheckIRC(const std::string & src) {
	const std::string good = ReadText(src + "/samples/sample.irc");
	Check(!good.empty(), "sample.irc is readable");
	const ReadResult whole = ReadAs(good, kGAMESSIRCType);
	Check(whole.status == 1 && whole.irc == std::vector<long>({1, 2, 3}), "sample.irc reads three points");

	// A point whose number, path length or energy is unreadable cannot be placed
	// in the sequence, wherever it is: the file is refused, with the line.
	const struct {
		const char *from, *to, *why;
	} damage[] = {
		{"POINT=   1", "POINT=   x", "number of the IRC point"},
		{"POINT=   2", "POINT=   x", "number of the IRC point"},
		{"STOTAL=    .29994", "STOTAL=    xxxxx", "STOTAL"},
		{"POINT=   2 STOTAL=    .59986", "POINT=   2 STOTAL=    xxxxx", "STOTAL"},
		{"POINT=   2 STOTAL=    .59986", "POINT=   2", "STOTAL"},
	};
	for (const auto & d : damage) {
		std::string bad = good;
		Check(Replace(bad, d.from, d.to), std::string("sample.irc has ") + d.from);
		const ReadResult read = ReadAs(bad, kGAMESSIRCType);
		CheckRefused(read, d.why, std::string("IRC with ") + d.to + " is refused");
		const std::string line =
			"line " +
			std::to_string(1 + std::count(bad.begin(), bad.begin() + bad.find(d.to), '\n')) + ":";
		CheckRefused(read, line, "and the line is named");
	}
	// Cut inside the atoms of the last point.
	const size_t last = good.find("POINT=   3");
	const size_t gradient = good.find("MASS-WEIGHTED GRADIENT", last);
	Check(last != std::string::npos && gradient != std::string::npos,
		  "sample.irc has a third point");
	const std::string cut = good.substr(0, good.rfind('\n', good.rfind('\n', gradient) - 1) + 1);
	Check(ReadAs(cut, kGAMESSIRCType).status < 0, "IRC cut inside a point is refused");
}

static std::string DRCPacket(const std::string & timeField) {
	return " ENERGY        ENERGY          ENERGY\n" +
		   (timeField + "  0.00159       -9.12870       -9.12710\n") +
		   "           CARTESIAN COORDINATES (BOHR)               VELOCITY (BOHR/FS)\n"
		   "  7.0     0.00000    0.00000    0.00000       0.00000    0.00000   -0.00616\n"
		   "  1.0    -0.92275    1.59824    0.00000       0.00000    0.00000    0.02851\n"
		   " ---------------------------------------------------------------------------\n";
}

static void CheckDRC() {
	const ReadResult whole = ReadAs(DRCPacket("   0.0000") + DRCPacket("   0.5000") + DRCPacket("   1.0000"),
									kGAMESSDRCType);
	Show("whole DRC", whole);
	Check(whole.status == 1 && whole.irc == std::vector<long>({1, 2, 3}), "synthetic DRC reads three points");

	// A time or energies that are not numbers would be the previous packet's.
	std::string damaged = DRCPacket("   0.5000");
	Check(Replace(damaged, "-9.12710", "xxxxxxx"), "damage the energies");
	std::string atom = DRCPacket("   0.5000");
	Check(Replace(atom, "1.59824", "xxxxxxx"), "damage an atom");
	const std::pair<std::string, const char *> cases[] = {
		{DRCPacket("   ??????"), "expected the time"},
		{damaged, "expected the energies"},
		{atom, "atom 2 of 2"},
	};
	for (const auto & [packet, why] : cases) {
		CheckRefused(ReadAs(packet + DRCPacket("   1.0000"), kGAMESSDRCType), why,
					 "DRC with a damaged first packet is refused");
		CheckRefused(
			ReadAs(DRCPacket("   0.0000") + packet + DRCPacket("   1.0000"), kGAMESSDRCType), why,
			"DRC with a damaged later packet is refused");
	}
}

/// The longest frequency token the line buffer lets through. Lines are cut at
/// 253 characters, so this cannot overflow the token buffers today; the test
/// keeps it that way if either limit changes.
static void CheckVibrations(const std::string & src) {
	std::string log = ReadText(src + "/tests/golden/inputs/gamess/exam10.log");
	Check(Replace(log, "FREQUENCY:         3.97", "FREQUENCY:  " + std::string(400, 'A')),
		  "exam10.log has a frequency line to damage");
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	TextBuffer buffer(log);
	long status = -2;
	try {
		status = reader.Read(&buffer.file, kGAMESSlogType);
	} catch (...) {
	}
	Check(status == 1, "log with an over-long frequency token reads");
	const VibRec * vibs = NULL;
	for (long i = 0; i < data.GetNumFrames() && !vibs; i++) vibs = data.GetFrame(i)->GetFrequencies();
	Check(vibs && !vibs->Frequencies.empty(), "the frequencies are kept");
	if (vibs && !vibs->Frequencies.empty()) {
		const std::string & first = vibs->Frequencies[0];
		Check(first.size() > 200 && first.size() < 256 && first.find_first_not_of('A') == std::string::npos,
			  "the over-long token is cut to the buffer, not past it");
	}
}

/// A Molekel file whose orbital coefficients or atoms cannot be read is refused.
static void CheckMKL() {
	const std::string good = "$COORD\n1 0.0 0.0 0.0\n$END\n"
							 "$BASIS\n1 S 1.00\n1.0 1.0\n$END\n"
							 "$COEFF_ALPHA\na1g\n-0.5\n1.0\n$END\n";
	{
		MoleculeData data(NULL);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		TextBuffer buffer(good);
		Check(reader.Read(&buffer.file, MolekelFile) == 1 &&
				  data.GetCurrentFramePtr()->GetOrbitalSetVector().size() == 1,
			  "MKL file reads one orbital set");
	}
	std::string coefficient = good, atom = good;
	Check(Replace(coefficient, "-0.5\n1.0", "-0.5\nx"), "damage the coefficient");
	Check(Replace(atom, "1 0.0 0.0 0.0", "1 0.0 0.0 x"), "damage the atom");
	CheckRefused(ReadAs(coefficient, MolekelFile), "line 11: an orbital coefficient",
				 "MKL file with an unreadable coefficient is refused");
	CheckRefused(ReadAs(atom, MolekelFile),
				 "line 2: ", "MKL file with an unreadable atom is refused");
}

/// The orbital occupancies of each orbital set of a log's first frame, after
/// reading it; empty when the read fails. density, when given, tells whether a
/// density or MEP surface could be computed from what was read.
static std::vector<std::vector<float>> ReadOccupancies(const std::string & log,
													   bool * density = NULL) {
	std::vector<std::vector<float>> result;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	TextBuffer buffer(log);
	if (reader.Read(&buffer.file, kGAMESSlogType) != 1) return result;
	for (const auto & set : data.GetCurrentFramePtr()->GetOrbitalSetVector())
		result.push_back(set->OrbOccupation);
	if (density) *density = data.TotalDensityPossible() || data.MEPCalculationPossible();
	return result;
}

/// How GAMESS ends the log of a run that failed: complete, though the run is not.
static const char * const kLogEnd = "\n EXECUTION OF GAMESS TERMINATED -ABNORMALLY- AT 10:00:00\n";

/// A localized orbital section cut short in its first block: there is no
/// orbital set to label, and the sets read before it are kept. (The SVD
/// external heading has no case of its own: the reader reads it as plain
/// localized orbitals.)
static void CheckLocalized(const std::string & src) {
	const std::string log = ReadText(src + "/tests/golden/inputs/gamess/exam02.log");
	const std::string boys = "THE BOYS LOCALIZED ORBITALS ARE";
	const size_t heading = log.find(boys);
	Check(heading != std::string::npos, "exam02.log has localized orbitals");
	if (heading == std::string::npos) return;
	const size_t before = ReadOccupancies(log.substr(0, heading) + kLogEnd).size();
	Check(before > 0, "exam02.log has orbital sets before the localized ones");

	for (const char * name : {"NONORTHOGONAL PPA SVD", "PPA SVD", "SPLITQA", "ORDERED EXTERNAL"}) {
		std::string cut = log;
		Check(Replace(cut, boys, std::string(name) + " LOCALIZED ORBITALS"), "rename the heading");
		const size_t end = cut.find("    5  C  1  Z", heading);
		Check(end != std::string::npos, "there is a line to cut at");
		if (end == std::string::npos) return;
		cut.resize(end);
		std::vector<std::string> errors;
		mmp::SetLogSink([&errors](const mmp::LogRecord & record) {
			if (record.level == mmp::LogLevel::Error) errors.push_back(record.message);
		});
		const size_t sets = ReadOccupancies(cut + kLogEnd).size();
		mmp::SetLogSink(mmp::LogSink());
		Check(sets == before, std::string(name) + " localized orbitals cut short are skipped");
		Check(!errors.empty() &&
				  errors.front().find("localized orbitals failed: ") != std::string::npos,
			  std::string(name) + " localized orbitals: the failure is logged");
	}
}

/// GVB orbital counts that do not fit the basis, and a log without the GVB
/// input echo: the orbitals are read, without occupancies.
static void CheckGVB(const std::string & src) {
	const std::string log = ReadText(src + "/tests/golden/inputs/gamess/exam21.log");
	const std::vector<std::vector<float>> whole = ReadOccupancies(log);
	Check(!whole.empty() && !whole[0].empty(), "exam21.log reads orbital occupancies");

	const struct {
		const char * from;
		const char * to;
		const char * what;
	} damage[] = {
		{"NCO    =    3", "NCO    = 9999", "more core orbitals than basis functions"},
		{"NCO    =    3", "NCO    =  -50", "a negative core orbital count"},
		{"NO     =    1", "NO     = 9999", "an open shell past the basis"},
		{"ROHF-GVB INPUT PARAMETERS", "ROHF-GVB INPUT PARAMETERZ", "no GVB input echo"},
	};
	for (const auto & d : damage) {
		std::string bad = log;
		Check(Replace(bad, d.from, d.to), "damage the GVB input echo");
		bool density = true;
		const std::vector<std::vector<float>> read = ReadOccupancies(bad, &density);
		Check(!read.empty() && read[0].empty() && !density,
			  std::string("GVB log with ") + d.what + " reads orbitals without occupancies");
	}
}

static void CheckBasis(const std::string & src) {
	const std::string log = ReadText(src + "/tests/golden/inputs/gamess/exam01.log");
	const size_t at = log.find("ATOMIC BASIS SET");
	Check(at != std::string::npos, "exam01.log has a basis set");
	if (at == std::string::npos) return;
	const std::string text = log.substr(at);

	// exam01 has three atoms (C, H, H). Offering one: the second atom label
	// of the basis has no atom to map to.
	std::unique_ptr<mpAtom[]> atoms(new mpAtom[1]);
	TextBuffer buffer(text);
	std::unique_ptr<BasisSet> basis = BasisSet::ParseGAMESSBasisSet(&buffer.file, 1, atoms.get());
	Check(basis == NULL, "basis set naming more atoms than the molecule has is refused");

	// A shell label that is not a shell type: the parse throws DataError after
	// the BasisSet is allocated, which must not leak it (reported by
	// LeakSanitizer in the sanitizer build).
	std::string unknown = text;
	Check(Replace(unknown, " S ", " Z "), "damage a shell label");
	std::unique_ptr<mpAtom[]> threeAtoms(new mpAtom[3]);
	TextBuffer damaged(unknown);
	bool threw = false;
	std::unique_ptr<BasisSet> parsed;
	try {
		parsed = BasisSet::ParseGAMESSBasisSet(&damaged.file, 3, threeAtoms.get());
	} catch (const DataError &) {
		threw = true;
	}
	Check(threw, "basis set with an unknown shell type throws DataError");
}

/// An element the CML reader does not know is passed over, whatever came before it.
static void CheckUnknownCMLElement() {
	const std::string molecule =
		"<molecule><atomArray><atom id=\"a1\" elementType=\"He\" x3=\"0\" y3=\"0\" z3=\"0\"/>"
		"</atomArray></molecule>";
	TextBuffer buffer("<?xml version=\"1.0\"?>\n<cml>" + molecule + "<bogus></bogus></cml>\n");
	MoleculeData data(NULL);
	Progress progress;
	const long status = data.OpenCMLFile(&buffer.file, gPreferences, NULL, &progress, true);
	Check(status > 0 && data.GetNumFrames() == 1 && data.GetFrame(0)->GetNumAtoms() == 1,
		  "an unknown CML element does not add a frame (" + std::to_string(data.GetNumFrames()) +
			  " frames)");
}

static long ReadCML(const std::string & body, MoleculeData & data) {
	TextBuffer buffer("<?xml version=\"1.0\"?>\n<cml>" + body + "</cml>\n");
	Progress progress;
	return data.OpenCMLFile(&buffer.file, gPreferences, NULL, &progress, true);
}

static const char * const kTwoAtoms =
	"<atomArray><atom id=\"a1\" elementType=\"H\" x3=\"0\" y3=\"0\" z3=\"0\"/>"
	"<atom id=\"a2\" elementType=\"H\" x3=\"0\" y3=\"0\" z3=\"0.74\"/></atomArray>";

/// Self-closing elements have no text, and some elements lack their attribute;
/// each is passed over, not read through a null pointer.
static void CheckCMLSelfClosing() {
	const std::string molecule = std::string("<molecule>") + kTwoAtoms + "</molecule>";
	{
		MoleculeData data(NULL);
		const long status = ReadCML(
			molecule + "<metadataList><metadata name=\"FRAGNAMEList\"><FRAGNAME/>"
					   "<FRAGNAME>water</FRAGNAME></metadata></metadataList>",
			data);
		const std::vector<std::string> & names = CoreAccess::FragmentNames(data);
		Check(status > 0 && names == std::vector<std::string>({"", "water"}),
			  "an empty FRAGNAME is an empty name in its place");
	}
	for (const char * fragment : {"<Fragment name=\"water\"/>", "<Fragment>text</Fragment>",
								  "<Fragment/>"}) {
		MoleculeData data(NULL);
		const long status = ReadCML(molecule + "<metadataList><metadata name=\"FragmentDefinitions\">" +
										fragment + "</metadata></metadataList>",
									data);
		Check(status > 0 && CoreAccess::FragmentDefinitions(data) == 0,
			  std::string("a fragment definition that is incomplete is passed over: ") + fragment);
	}
	MoleculeData data(NULL);
	const long status = ReadCML(std::string("<molecule>") + kTwoAtoms +
									"<bond><string builtin=\"atomRef\">a1</string>"
									"<string builtin=\"atomRef\"/></bond></molecule>",
								data);
	Check(status > 0 && data.GetNumFrames() == 1 && data.GetFrame(0)->GetNumAtoms() == 2 &&
			  data.GetFrame(0)->GetNumBonds() == 0,
		  "an empty atomRef names no atom");
}

/// Arrays and matrices of numbers without text, where a count says there are
/// numbers: nothing is parsed from a null pointer.
static void CheckCMLEmptyArrays() {
	const std::string molecule = std::string("<molecule>") + kTwoAtoms + "</molecule>";
	const auto metadata = [&molecule](const std::string & name, const std::string & content) {
		return molecule + "<metadataList><metadata name=\"" + name + "\">" + content +
			   "</metadata></metadataList>";
	};
	for (const char * title : {"ConnectionList", "Values", "Types"}) {
		MoleculeData data(NULL);
		const long status = ReadCML(
			metadata("InternalCoordinates", std::string("<MOPacInternalCoordinates count=\"2\">"
														"<array title=\"") +
												title + "\"/></MOPacInternalCoordinates>"),
			data);
		Check(status > 0, std::string("internal coordinates with an empty ") + title + " array read");
	}

	const std::string basis = "<BasisSet MapLength=\"2\" NumberBasisShells=\"1\" "
							  "NumberBasisFunctions=\"1\">";
	for (const char * content :
		 {"<array title=\"Map\"/>", "<array title=\"NuclearCharge\"/>",
		  "<BasisShell ShellType=\"0\" NumberPrimitives=\"1\"><array title=\"Exponent\"/></BasisShell>",
		  "<BasisShell ShellType=\"0\" NumberPrimitives=\"1\">"
		  "<array title=\"NormalizedCoefficient\"/></BasisShell>",
		  "<BasisShell ShellType=\"0\" NumberPrimitives=\"1\">"
		  "<array title=\"InputCoefficient\"/></BasisShell>"}) {
		MoleculeData data(NULL);
		const long status = ReadCML(metadata("BasisSet", basis + content + "</BasisSet>"), data);
		Check(status > 0 && data.GetBasisSet() == NULL,
			  std::string("a basis set with an empty array is dropped: ") + content);
	}

	{
		MoleculeData data(NULL);
		const long status = ReadCML(std::string("<molecule>") + kTwoAtoms +
										"<list><Gradient>"
										"<matrix title=\"Cartesian Gradient\" columns=\"3\" rows=\"2\"/>"
										"</Gradient></list></molecule>",
									data);
		const GradientData * gradient = status > 0 ? CoreAccess::Gradient(data) : NULL;
		Check(status > 0 && (!gradient || !gradient->GradientVectorAvailable(2)),
			  "an empty gradient matrix gives no gradient vectors");
	}

	// As a list that is cut short, an empty one refuses the file.
	MoleculeData data(NULL);
	const long status = ReadCML(metadata("InputOptions", "<InputOptions><FMOGroup>"
														 "<array title=\"FragmentIdArray\" size=\"2\"/>"
														 "</FMOGroup></InputOptions>"),
								data);
	Check(status == 0, "an empty fragment id array refuses the file");
}

/// An input option array under a name that is not known is skipped: it is not
/// read as the GVB degeneracies or the NPREO values.
static void CheckCMLUnknownInputArray() {
	MoleculeData data(NULL);
	const long status = ReadCML(std::string("<molecule>") + kTwoAtoms +
									"</molecule><metadataList><metadata name=\"InputOptions\">"
									"<InputOptions><SCFGroup>"
									"<GVBOpenShellCount>2</GVBOpenShellCount>"
									"<array title=\"bogus\" size=\"2\">1 1</array>"
									"</SCFGroup></InputOptions></metadata></metadataList>",
								data);
	const InputData * input = status > 0 ? data.GetInputData() : NULL;
	SCFGroup * scf = input ? input->SCF.get() : NULL;
	Check(scf && scf->GetGVBNumOpenShells() == 2 && scf->GetGVBOpenShellDeg(0) == 0 &&
			  scf->GetGVBOpenShellDeg(1) == 0,
		  "an input array with an unknown name is skipped");
}

/// A CML1 bond names its atoms in two <string builtin="atomRef"> children.
static void CheckCML1Bonds() {
	const auto bond = [](const std::string & content) {
		return std::string("<molecule>") + kTwoAtoms +
			   "<bond><string builtin=\"atomRef\">a1</string>"
			   "<string builtin=\"atomRef\">a2</string>" +
			   content + "</bond></molecule>";
	};
	const std::pair<const char *, BondOrder> cases[] = {
		{"", BondOrder::kSingleBond},
		{"<string builtin=\"order\">2</string>", BondOrder::kDoubleBond}};
	for (const auto & [content, order] : cases) {
		MoleculeData data(NULL);
		const long status = ReadCML(bond(content), data);
		const Frame * frame = data.GetFrame(0);
		bool ok = status > 0 && frame->GetNumBonds() == 1;
		if (ok) {
			const Bond & b = frame->GetBond(0);
			ok = b.Atom1 == 1 && b.Atom2 == 0 && b.Order == order; // higher index first
		}
		Check(ok, std::string("a CML1 bond joins its two atoms, with order ") +
					  std::to_string(static_cast<int>(order)) + " (" +
					  std::to_string(frame->GetNumBonds()) + " bonds)");
	}
}

/// A fragment definition with no text between its tags is skipped, as a
/// self-closing one is.
static void CheckCMLEmptyFragment() {
	const std::string molecule = std::string("<molecule>") + kTwoAtoms + "</molecule>";
	for (const char * text : {"", " ", "\n\t\n"}) {
		MoleculeData data(NULL);
		const long status = ReadCML(molecule +
										"<metadataList><metadata name=\"FragmentDefinitions\">"
										"<Fragment name=\"water\">" +
										text + "</Fragment></metadata></metadataList>",
									data);
		Check(status > 0 && CoreAccess::FragmentDefinitions(data) == 0,
			  "an empty fragment definition is passed over (status " + std::to_string(status) +
				  ", text length " + std::to_string(std::strlen(text)) + ")");
	}
}

/// The z-matrix of a CML file is kept only if it holds as many numbers as it
/// says; one that does not is dropped and the rest of the file read.
static void CheckCMLZMatrix() {
	const auto array = [](const std::string & title, const std::string & numbers) {
		return "<array title=\"" + title + "\">" + numbers + "</array>";
	};
	const std::string six = "0 0 0 0 0 0";
	const std::string complete =
		array("ConnectionList", six) + array("Values", "0 0 0 0.74 0 0") + array("Types", six);
	const auto read = [](const std::string & count, const std::string & arrays,
						 MoleculeData & data) {
		return ReadCML(std::string("<molecule>") + kTwoAtoms +
						   "</molecule><metadataList><metadata name=\"InternalCoordinates\">"
						   "<MOPacInternalCoordinates count=\"" +
						   count + "\">" + arrays +
						   "</MOPacInternalCoordinates></metadata></metadataList>",
					   data);
	};
	const auto zmatrix = [](const MoleculeData & data) -> MOPacInternals * {
		Internals * internals = data.GetInternalCoordinates();
		return internals ? internals->GetMOPacStyle() : NULL;
	};
	{
		MoleculeData data(NULL);
		const long status = read("6", complete, data);
		MOPacInternals * z = status > 0 ? zmatrix(data) : NULL;
		Check(z && z->GetValue(1, 0) == 0.74f, "a complete z-matrix is read");
	}
	const std::pair<const char *, std::string> damaged[] = {
		{"-3", complete},
		{"-3", ""},
		{"1000000000000002", complete}, // a multiple of 3
		{"4", complete},                // not whole atoms
		{"9", complete},
		{"6", array("ConnectionList", six) + array("Values", six) + array("Types", "0 0")},
		{"6", array("ConnectionList", six) + array("Values", "0 x") + array("Types", six)},
		{"6", array("ConnectionList", "0") + array("Values", six) + array("Types", six)},
		{"6", array("ConnectionList", six) + array("Values", six)},
	};
	for (const auto & [count, arrays] : damaged) {
		MoleculeData data(NULL);
		const long status = read(count, arrays, data);
		Check(status > 0 && data.GetFrame(0)->GetNumAtoms() == 2 && !zmatrix(data),
			  std::string("a damaged z-matrix is dropped: count ") + count + " " + arrays);
	}
}

/// A fragment id array with a size that the text cannot hold, or a negative
/// one, refuses the file without allocating for it.
static void CheckCMLFragmentIdCount() {
	for (const char * size : {"-1", "3", "1000000000000000"}) {
		MoleculeData data(NULL);
		const long status = ReadCML(std::string("<molecule>") + kTwoAtoms +
										"</molecule><metadataList><metadata name=\"InputOptions\">"
										"<InputOptions><FMOGroup>"
										"<array title=\"FragmentIdArray\" size=\"" +
										size +
										"\">1 2</array></FMOGroup></InputOptions>"
										"</metadata></metadataList>",
									data);
		Check(status == 0,
			  std::string("a fragment id array of the wrong size is refused: ") + size);
	}
}

/// Atoms given as attribute lists, with fewer ids than atoms: the list is not
/// read past its end (AddressSanitizer), and the atom with an id keeps it.
static void CheckCMLShortAtomIds() {
	std::string elements, coords;
	for (int i = 0; i < 40; i++) {
		elements += "H ";
		coords += std::to_string(i) + " ";
	}
	MoleculeData data(NULL);
	const long status =
		ReadCML("<molecule><atomArray atomID=\"the-only-named-hydrogen\" elementType=\"" +
					elements + "\" x3=\"" + coords + "\" y3=\"" + coords + "\" z3=\"" + coords +
					"\"/><bond atomRefs2=\"the-only-named-hydrogen 2\" order=\"S\"/>"
					"</molecule>",
				data);
	Check(status > 0 && data.GetFrame(0)->GetNumAtoms() == 40 &&
			  data.GetFrame(0)->GetNumBonds() == 1,
		  "a short atom id list leaves the other atoms unnamed");
}

/// Bonds given as attribute lists, with fewer orders than bonds: the list is
/// not read past its end (valgrind), and the bonds without one are single.
static void CheckCMLShortBondOrders() {
	std::string atoms = "<atomArray>";
	std::string first, second;
	for (int i = 0; i < 20; i++) {
		const std::string id = "the-hydrogen-atom-" + std::to_string(i);
		atoms += "<atom id=\"" + id + "\" elementType=\"H\" x3=\"" + std::to_string(i) +
				 "\" y3=\"0\" z3=\"0\"/>";
		if (i > 0) {
			first += "the-hydrogen-atom-0 ";
			second += id + " ";
		}
	}
	MoleculeData data(NULL);
	const long status =
		ReadCML("<molecule>" + atoms + "</atomArray><bondArray atomRef1=\"" + first +
					"\" atomRef2=\"" + second + "\" order=\"D\"/></molecule>",
				data);
	const Frame * frame = data.GetFrame(0);
	bool ok = status > 0 && frame->GetNumBonds() == 19;
	if (ok) {
		ok = frame->GetBondOrder(0) == BondOrder::kDoubleBond;
		for (long i = 1; i < frame->GetNumBonds(); i++)
			ok = ok && frame->GetBondOrder(i) == BondOrder::kSingleBond;
	}
	Check(ok, "a short bond order list leaves the other bonds single (" +
				  std::to_string(frame->GetNumBonds()) + " bonds)");
}

/// A rotation matrix with fewer than its 16 numbers is ignored, not half used.
static void CheckCMLShortRotationMatrix() {
	const std::string molecule = std::string("<molecule>") + kTwoAtoms + "</molecule>";
	for (const char * numbers : {"0 1 0 0 -1 0", "0 1 0 0 -1 0 x 0 0 0 1 0 0 0 0 1"}) {
		MoleculeData data(NULL);
		const long status = ReadCML(molecule +
										"<matrix title=\"Rotation Matrix\" rows=\"4\" "
										"columns=\"4\">" +
										numbers + "</matrix>",
									data);
		Check(status > 0 && CoreAccess::RotationIsIdentity(data),
			  std::string("a short rotation matrix is ignored: ") + numbers);
	}
}

/// Orbital arrays are not allocated for counts that their text cannot hold.
/// The set is dropped, as for a list that is cut short.
static void CheckCMLOrbitalCounts() {
	const auto array = [](const std::string & tag, const std::string & title,
						  const std::string & attributes) {
		return "<" + tag + " title=\"" + title + "\" " + attributes + ">1 0 0 1</" + tag + ">";
	};
	const std::pair<const char *, const char *> cases[] = {
		{"-1", "2"},
		{"1000000000000000", "2"},
		{"2", "-1"},
		{"4294967296", "4294967296"},
	};
	for (const auto & [orbitals, functions] : cases) {
		const std::string na = orbitals, nb = functions;
		MoleculeData data(NULL);
		const long status =
			ReadCML(std::string("<molecule>") + kTwoAtoms + "<list><OrbitalSet NumberAlpha=\"" +
						na + "\" NumberBasisFunctions=\"" + nb + "\">" +
						array("matrix", "Vectors", "columns=\"" + na + "\" rows=\"" + nb + "\"") +
						array("array", "Energies", "size=\"" + na + "\"") +
						array("array", "Symmetries", "size=\"" + na + "\"") +
						"</OrbitalSet></list></molecule>",
					data);
		Check(status > 0 && data.GetFrame(0)->GetOrbitalSetVector().empty(),
			  "orbital arrays with impossible counts are dropped: " + na + " x " + nb);
	}
	MoleculeData data(NULL);
	const long status =
		ReadCML(std::string("<molecule>") + kTwoAtoms +
					"<list><OrbitalSet NumberAlpha=\"2\" NumberBasisFunctions=\"2\">" +
					array("matrix", "Vectors", "columns=\"2\" rows=\"2\"") +
					"</OrbitalSet></list></molecule>",
				data);
	Check(status > 0 && data.GetFrame(0)->GetOrbitalSetVector().size() == 1,
		  "a complete orbital set is read");
}

/// A basis set that declares more shells, atoms or primitives than it holds is
/// dropped; the rest of the file is read.
static void CheckCMLBasisCounts() {
	const std::string exponent = "<array title=\"Exponent\">1.5</array>";
	const std::string coefficient = "<array title=\"NormalizedCoefficient\">0.5</array>";
	const std::string map = "<array title=\"Map\">0 0 0 0</array>";
	const auto shell = [](const std::string & primitives, const std::string & arrays) {
		return "<BasisShell ShellType=\"0\" NumberPrimitives=\"" + primitives + "\">" + arrays +
			   "</BasisShell>";
	};
	const auto read = [](const std::string & atoms, const std::string & shells,
						 const std::string & content, MoleculeData & data) {
		return ReadCML(
			std::string("<molecule>") + kTwoAtoms +
				"</molecule><metadataList><metadata name=\"BasisSet\"><BasisSet MapLength=\"" +
				atoms + "\" NumberBasisShells=\"" + shells + "\" NumberBasisFunctions=\"1\">" +
				content + "</BasisSet></metadata></metadataList>",
			data);
	};
	const std::string good = shell("1", exponent + coefficient);
	{
		MoleculeData data(NULL);
		const long status = read("2", "1", good + map, data);
		Check(status > 0 && data.GetBasisSet() != NULL, "a complete basis set is read");
	}
	const struct {
		const char * what;
		std::string atoms, shells, content;
	} damaged[] = {
		{"more shells than given", "2", "3", good + map},
		{"an impossible shell count", "2", "1000000000000000", good + map},
		{"an impossible atom count", "1000000000000000", "1", good + map},
		{"no atom map", "2", "1", good},
		{"a shell without exponents", "2", "1", shell("1", coefficient) + map},
		{"a shell without coefficients", "2", "1", shell("1", exponent) + map},
		{"more primitives than fit the shell", "2", "1", shell("65537", "") + map},
	};
	for (const auto & c : damaged) {
		MoleculeData data(NULL);
		const long status = read(c.atoms, c.shells, c.content, data);
		Check(status > 0 && data.GetBasisSet() == NULL,
			  std::string("a basis set is dropped with ") + c.what);
	}
}

/// A gradient matrix with more rows than its text can hold gives no vectors;
/// nothing is allocated for them and the file is read.
static void CheckCMLGradientRows() {
	MoleculeData data(NULL);
	const long status =
		ReadCML(std::string("<molecule>") + kTwoAtoms +
					"<list><Gradient><matrix title=\"Cartesian Gradient\" columns=\"3\" "
					"rows=\"1000000000000000\">0 0 0 0 0 0</matrix></Gradient></list>"
					"</molecule>",
				data);
	const GradientData * gradient = status > 0 ? CoreAccess::Gradient(data) : NULL;
	Check(status > 0 && (!gradient || !gradient->GradientVectorAvailable(2)),
		  "a gradient with impossible rows is left out (status " + std::to_string(status) + ")");
}

/// Normal modes are indexed by their count, so a record that holds fewer
/// labels or vectors than it declares is left with no modes.
static void CheckCMLModeCounts() {
	const auto matrix = [](const std::string & rows, const std::string & numbers) {
		return "<matrix title=\"Normal Modes\" columns=\"3\" rows=\"" + rows + "\">" + numbers +
			   "</matrix>";
	};
	const auto labels = [](const std::string & list) {
		return "<array title=\"Frequencies\">" + list + "</array>";
	};
	const std::string four = "1 0 0 0 1 0 0 0 1 1 1 1";
	const auto read = [](const std::string & modes, const std::string & content,
						 MoleculeData & data) {
		return ReadCML(std::string("<molecule>") + kTwoAtoms + "<list><NormalModes NumberModes=\"" +
						   modes + "\">" + content + "</NormalModes></list></molecule>",
					   data);
	};
	for (const char * list : {"100|200", "100|"}) {
		MoleculeData data(NULL);
		const long status = read("2", labels(list) + matrix("4", four), data);
		const VibRec * vibs = status > 0 ? data.GetFrame(0)->GetFrequencies() : NULL;
		Check(vibs && vibs->NumModes == 2 && vibs->Frequencies.size() == 2 &&
				  vibs->NormMode.size() == 4,
			  std::string("complete normal modes are read: ") + list);
	}
	const std::pair<const char *, std::string> damaged[] = {
		{"2", labels("100|200")},
		{"2", labels("100|200") + matrix("4", "1 0 0")},
		{"2", labels("100|200") + matrix("2", "1 0 0 0 1 0")},
		{"2", matrix("4", four)},
		{"4", labels("100|200") + matrix("8", four + " " + four)},
		{"-1", labels("100|200") + matrix("4", four)},
		{"1000000000000000", labels("100|200")},
		{"500000000000000", labels("100|200") + matrix("1000000000000000", four)},
	};
	for (const auto & [modes, content] : damaged) {
		MoleculeData data(NULL);
		const long status = read(modes, content, data);
		const VibRec * vibs = status > 0 ? data.GetFrame(0)->GetFrequencies() : NULL;
		Check(status > 0 && (!vibs || (vibs->NumModes == 0 && vibs->NormMode.empty() &&
									   !vibs->Frequencies.empty())),
			  std::string("damaged normal modes are dropped: ") + modes + " " + content);
	}
}

/// A frequency line that ends right after its last number: the check for the
/// trailing "I" of an imaginary mode must not look past the end of the line,
/// at what an earlier, longer line left in the buffer.
static void CheckFrequencyLineEnd() {
	// One atom, so three modes, one per block. The last line of the first
	// block leaves an 'I' just past where the second frequency line ends
	// (the reader takes a line from the keyword on).
	const std::string xyz = "                     0.1\n                     0.2\n";
	const std::string text = " NORMAL COORDINATE ANALYSIS\n"
							 "  FREQUENCY:    100.00 I\n\n" +
							 xyz +
							 "                    1I\n"
							 "  FREQUENCY:    200.00\n\n" +
							 xyz +
							 "                     0.3\n"
							 "  FREQUENCY:    300.00\n\n" +
							 xyz + "                     0.3\n";
	MoleculeData data(NULL);
	Frame & frame = *data.GetCurrentFramePtr();
	frame.AddAtom(1, CPoint3D(0.0f, 0.0f, 0.0f));
	Progress progress;
	TextBuffer buffer(text);
	frame.ParseNormalModes(&buffer.file, &progress, gPreferences);
	const VibRec * vibs = frame.GetFrequencies();
	Check(vibs && vibs->Frequencies == std::vector<std::string>({"100.00i", "200.00", "300.00"}),
		  "a frequency at the end of its line is not marked imaginary by stale text");
}

/// A Molekel file's $FREQ group: the modes are stored as atoms times modes,
/// whatever the two counts are.
static void CheckMKLModes() {
	// Three atoms and one mode, then two atoms and three modes.
	const std::string oneMode = "$COORD\n1 0.0 0.0 0.0\n1 0.0 0.0 1.0\n1 0.0 1.0 0.0\n$END\n"
								"$FREQ\na\n100.0\n1 2 3\n4 5 6\n7 8 9\n$END\n";
	const std::string threeModes = "$COORD\n1 0.0 0.0 0.0\n1 0.0 0.0 1.0\n$END\n"
								   "$FREQ\na a a\n100.0 200.0 300.0\n"
								   "1 2 3 4 5 6 7 8 9\n10 11 12 13 14 15 16 17 18\n$END\n";
	const struct {
		const std::string & text;
		size_t atoms, modes;
		float last; // z of the last atom in the last mode
		const char * what;
	} cases[] = {{oneMode, 3, 1, 9.0f, "three atoms, one mode"},
				 {threeModes, 2, 3, 18.0f, "two atoms, three modes"}};
	for (const auto & c : cases) {
		MoleculeData data(NULL);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		TextBuffer buffer(c.text);
		const long status = reader.Read(&buffer.file, MolekelFile);
		const VibRec * vibs = data.GetCurrentFramePtr()->GetFrequencies();
		Check(status == 1 && vibs && vibs->Frequencies.size() == c.modes &&
				  vibs->NormMode.size() == c.atoms * c.modes && vibs->NormMode.back().z == c.last,
			  std::string("MKL normal modes are complete: ") + c.what);
	}
}

/// A current mode outside the modes that are there (a file can set it, and a
/// VibRec can hold no modes) must be left alone, not indexed with.
static void CheckCurrentMode() {
	const std::string text = "$COORD\n1 0.0 0.0 0.0\n1 0.0 0.0 1.0\n$END\n"
							 "$FREQ\na a\n100.0 200.0\n1 2 3 4 5 6\n7 8 9 10 11 12\n$END\n";
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	TextBuffer buffer(text);
	reader.Read(&buffer.file, MolekelFile);
	VibRec * vibs = data.GetCurrentFramePtr()->GetFrequencies();
	Check(vibs && vibs->NumModes == 2 && vibs->NormMode.size() == 4, "two modes of two atoms");
	if (!vibs || vibs->NormMode.size() != 4) return;

	Check(vibs->GetModeVectors(1, 2) == &vibs->NormMode[2] && !vibs->GetModeVectors(2, 2) &&
			  !vibs->GetModeVectors(-1, 2) && !vibs->GetModeVectors(0, 0) &&
			  !vibs->GetModeVectors(1, 3),
		  "mode vectors are given only for modes that are stored");
	Check(vibs->GetFrequencyText(1) == "200.0" && vibs->GetFrequencyText(-1).empty() &&
			  vibs->GetFrequencyText(2).empty(),
		  "frequency text is given only for frequencies that are stored");

	vibs->CurrentMode = 1;
	data.InvertMode();
	Check(vibs->NormMode[2].x == -4.0f && vibs->NormMode[0].x == 1.0f,
		  "the current mode is inverted");
	for (const long mode : {-1L, 2L, 1000000L}) {
		vibs->CurrentMode = mode;
		data.InvertMode();
		Check(vibs->NormMode[0].x == 1.0f && vibs->NormMode[2].x == -4.0f,
			  "inverting mode " + std::to_string(mode) + " changes nothing");
	}
	// Modes that are announced but have no vectors, then no modes at all.
	vibs->NormMode.clear();
	vibs->CurrentMode = 0;
	data.InvertMode();
	vibs->NumModes = 0;
	vibs->Frequencies.clear();
	data.InvertMode();
	Check(vibs->NormMode.empty(), "inverting with no modes does nothing");
}

/// The formats of the z-matrix parsers.
enum ZMatrixFormat { kGaussianStyle, kGamessUK, kMopac };

/// The number of atoms read from a z-matrix, or -1 when it is refused with the
/// number of its last line.
static long ReadZMatrix(ZMatrixFormat format, const std::string & lines) {
	const std::string text = format == kGaussianStyle ? lines + " $END\n"
							 : format == kGamessUK    ? "ZMAT\n" + lines + "END\n"
													  : lines;
	MoleculeData data(NULL);
	TextBuffer buffer(text);
	try {
		if (format == kGaussianStyle)
			data.ParseZMatrix(&buffer.file, 4, gPreferences);
		else if (format == kGamessUK)
			data.ParseGAMESSUKZMatrix(&buffer.file, gPreferences);
		else
			data.ParseMOPACZMatrix(&buffer.file, 4, gPreferences);
	} catch (const DataError & e) {
		const long last = std::count(lines.begin(), lines.end(), '\n') + (format == kGamessUK);
		const std::string where = "line " + std::to_string(last) + ": ";
		return std::string(e.what()).rfind(where, 0) == 0 ? -1 : -2;
	}
	return data.GetCurrentFramePtr()->GetNumAtoms();
}

/// A z-matrix line may only refer to atoms above it. Any other index refuses
/// the z-matrix, naming the line.
static void CheckZMatrixConnections() {
	const std::string two = "O\nH 1 0.96\n";
	const std::string three = two + "H 1 0.96 2 104.5\n";
	for (const ZMatrixFormat format : {kGaussianStyle, kGamessUK}) {
		const std::string name = format == kGaussianStyle ? "z-matrix: " : "GAMESS-UK z-matrix: ";
		Check(ReadZMatrix(format, three + "H 1 0.96 2 104.5 3 120\n") == 4,
			  name + "four good lines are read");
		std::vector<std::string> bad = {"O\nH 0 0.96\n", two + "H 1 0.96 0 104.5\n",
										three + "H 1 0.96 2 104.5 -1 120\n",
										three + "H 1 0.96 2 104.5 4 120\n"};
		for (const char * bond : {"0", "-7", "3", "9"})
			bad.push_back(two + "H " + bond + " 0.96 1 104.5\n");
		for (const std::string & lines : bad)
			Check(ReadZMatrix(format, lines) == -1,
				  name + "a connection that is not above is refused: " + lines);
	}
	const std::string mopac = "O\nH 0.96\nH 0.96 1 104.5 1 2 1\n";
	Check(ReadZMatrix(kMopac, mopac + "H 0.96 1 104.5 1 90 1 1 2 3\n") == 4,
		  "MOPAC z-matrix: four good lines are read");
	Check(ReadZMatrix(kMopac, "O\nH 0.96\nH 0.96 1 104.5 1 0 1\n") == -1,
		  "MOPAC z-matrix: third atom bonded to atom 0 is refused");
	Check(ReadZMatrix(kMopac, mopac + "H 0.96 1 104.5 1 90 1 1 2 -1\n") == -1,
		  "MOPAC z-matrix: dihedral to atom -1 is refused");
	Check(ReadZMatrix(kMopac, mopac + "H 0.96 1 104.5 1 90\n") == -1,
		  "MOPAC z-matrix: missing connections are refused");

	// The same rule holds for any caller of the storage itself.
	MOPacInternals internals(12);
	for (const long connection : {-1L, 2L, 3L})
		internals.AddInternalCoordinate(2, connection, 0, 1.0f);
	Check(internals.GetConnection(2, 0) == 0,
		  "a connection that is not an earlier atom is not stored");
}

/// Storage for exactly the atoms added: the last atom's coordinates fit, and
/// they are counted; one atom more does not fit.
static void CheckZMatrixCapacity() {
	MOPacInternals internals(6); // two atoms
	internals.AddInternalCoordinate(1, 0, 0, 1.5f);
	internals.AddInternalCoordinate(2, 0, 0, 2.5f); // no room: must not be written
	internals.AddInternalCoordinate(2, 1, 1, 90.0f);
	Check(internals.GetValue(1, 0) == 1.5f, "the last atom that fits is stored");
	// A copy holds the coordinates counted as in use.
	MOPacInternals copy(&internals);
	Check(copy.GetValue(1, 0) == 1.5f, "a copy keeps the last atom's coordinates");

	// The count covers the last atom, so its values follow the Cartesians.
	MoleculeData data(NULL);
	Frame & frame = *data.GetCurrentFramePtr();
	frame.AddAtom(1, CPoint3D(0.0f, 0.0f, 0.0f));
	frame.AddAtom(1, CPoint3D(0.0f, 0.0f, 3.0f));
	internals.CartesiansToInternals(&data);
	Check(internals.GetValue(1, 0) == 3.0f, "the last atom's bond length is updated");
}

/// Runs a writer into a temporary file and returns what it wrote.
static std::string Written(const std::function<void(BufferFile &)> & write) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(std::tmpfile(), std::fclose);
	if (!file) return "<tmpfile failed>";
	{
		BufferFile buffer(file.get(), true);
		write(buffer);
	}
	std::fflush(file.get());
	std::rewind(file.get());
	std::string text;
	for (int c = std::fgetc(file.get()); c != EOF; c = std::fgetc(file.get()))
		text += static_cast<char>(c);
	return text;
}

static long CountOf(const std::string & text, const std::string & what) {
	long count = 0;
	for (size_t at = text.find(what); at != std::string::npos; at = text.find(what, at + 1))
		count++;
	return count;
}

/// The exports that write normal modes use only what is stored: a current mode
/// outside the modes, or modes without vectors or labels, are left out.
static void CheckExportModes() {
	const std::string text = "$COORD\n1 0.0 0.0 0.0\n1 0.0 0.0 1.0\n$END\n"
							 "$FREQ\na a\n100.0 200.0\n1 2 3 4 5 6\n7 8 9 10 11 12\n$END\n";
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	TextBuffer buffer(text);
	reader.Read(&buffer.file, MolekelFile);
	VibRec * vibs = data.GetCurrentFramePtr()->GetFrequencies();
	Check(vibs && vibs->NumModes == 2 && vibs->NormMode.size() == 4, "two modes to export");
	if (!vibs || vibs->NormMode.size() != 4) return;
	data.SetDrawMode(true);

	const auto xyz = [&data](bool allModes, bool animate) {
		return Written([&](BufferFile & out) {
			mmp::WriteXYZ(out, data, *gPreferences, false, allModes, animate);
		});
	};
	// The atom lines end in the z coordinate unless a mode's vector follows.
	const std::string bare = "0.0000 0.0000 1.0000\n";
	vibs->CurrentMode = 1;
	Check(CountOf(xyz(false, false), bare) == 0 &&
			  CountOf(xyz(false, true), "Frequency 200.0 ") == 20,
		  "the current mode is exported");
	for (const long mode : {-1L, 2L, 1000000L}) {
		vibs->CurrentMode = mode;
		Check(CountOf(xyz(false, false), bare) == 1 && xyz(false, true).empty(),
			  "no vectors are exported for current mode " + std::to_string(mode));
	}
	// Vectors for the first mode only, and then a label for the first only.
	vibs->NormMode = std::vector<CPoint3D>(vibs->NormMode.begin(), vibs->NormMode.begin() + 2);
	Check(CountOf(xyz(true, false), "Frequency ") == 1, "a mode without vectors is not exported");
	vibs->Frequencies = std::vector<std::string>({"100.0"});
	const std::string table = Written([&](BufferFile & out) { mmp::WriteFrequencies(out, data); });
	Check(CountOf(table, "\n") == 3 && CountOf(table, "100.0\t") == 1,
		  "a mode without a label has an empty one in the table");
}

/// A file's current mode that is not one of its modes is read as the first.
static void CheckCurrentModeRead() {
	const auto cml = [](const std::string & current) {
		return std::string("<molecule>") + kTwoAtoms +
			   "<list><NormalModes NumberModes=\"2\">"
			   "<scalar title=\"Current Mode\">" +
			   current +
			   "</scalar><array title=\"Frequencies\">100|200</array>"
			   "<matrix title=\"Normal Modes\" columns=\"3\" rows=\"4\">"
			   "1 0 0 0 1 0 0 0 1 1 1 1</matrix></NormalModes></list></molecule>";
	};
	const auto molplt = [](const std::string & mode) {
		return "NATOMS=2 MODE=" + mode +
			   "\ntitle\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n"
			   "MODE1= 100.0\n1 0 0\n0 1 0\nMODE2= 200.0\n0 0 1\n1 1 1\n";
	};
	const struct {
		const char * value;
		long cmlMode, molpltMode; // molplt counts from 1
	} cases[] = {{"1", 1, 0}, {"2", 0, 1}, {"3", 0, 0}, {"1000000", 0, 0}, {"-5", 0, 0}};
	for (const auto & c : cases) {
		MoleculeData data(NULL);
		const long status = ReadCML(cml(c.value), data);
		const VibRec * vibs = status > 0 ? data.GetFrame(0)->GetFrequencies() : NULL;
		Check(vibs && vibs->NumModes == 2 && vibs->CurrentMode == c.cmlMode,
			  std::string("CML current mode ") + c.value);

		MoleculeData plt(NULL);
		Progress progress;
		FileReader reader(&plt, gPreferences, &progress);
		TextBuffer buffer(molplt(c.value));
		reader.Read(&buffer.file, kMolType);
		const VibRec * modes = plt.GetCurrentFramePtr()->GetFrequencies();
		// MODE below 1 means no mode list to the MolPlt reader.
		Check(c.value[0] == '-'
				  ? !modes
				  : modes && modes->NumModes == 2 && modes->CurrentMode == c.molpltMode,
			  std::string("MolPlt current mode ") + c.value);
	}
}

/// A Molekel $FREQ group with more modes than three per atom: the first three
/// per atom are kept and the rest are not stored.
static void CheckMKLExtraModes() {
	// One atom, so three modes: four in one block, then two blocks of two.
	const std::string atom = "$COORD\n1 0.0 0.0 0.0\n$END\n$FREQ\n";
	const std::string oneBlock =
		atom + "a a a a\n100.0 200.0 300.0 400.0\n1 2 3 4 5 6 7 8 9 10 11 12\n$END\n";
	const std::string twoBlocks = atom + "a a\n100.0 200.0\n1 2 3 4 5 6\n"
										 "a a\n300.0 400.0\n7 8 9 10 11 12\n$END\n";
	for (const std::string & text : {oneBlock, twoBlocks}) {
		std::vector<std::string> warnings;
		mmp::SetLogSink([&warnings](const mmp::LogRecord & record) {
			if (record.level == mmp::LogLevel::Warning) warnings.push_back(record.message);
		});
		MoleculeData data(NULL);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		TextBuffer buffer(text);
		const long status = reader.Read(&buffer.file, MolekelFile);
		mmp::SetLogSink(mmp::LogSink());
		const VibRec * vibs = data.GetCurrentFramePtr()->GetFrequencies();
		Check(status == 1 && vibs && vibs->NumModes == 3 && vibs->Frequencies.size() == 3 &&
				  vibs->NormMode.size() == 3 && vibs->NormMode.back().z == 9.0f,
			  "MKL modes past three per atom are left out");
		Check(warnings.size() == 1, "and that is logged");
	}
}

/// An empty frequency label (a CML list can hold one) reads as zero, without
/// looking before its start for the imaginary mark.
static void CheckEmptyFrequency() {
	VibRec vibs;
	// A label with room of its own on the heap, so that AddressSanitizer sees
	// a read before it.
	std::string empty;
	empty.reserve(100);
	vibs.Frequencies.push_back(std::move(empty));
	Check(vibs.GetFrequency(0) == 0.0f, "an empty frequency label is zero");
}

/// A z-matrix line that cannot be read (a variable without a value, a line cut
/// short, a bad bond, an unknown element) refuses the z-matrix.
static void CheckZMatrixHalfReadAtom() {
	const std::string two = "O\nH 1 0.96\n";
	for (const ZMatrixFormat format : {kGaussianStyle, kGamessUK}) {
		const std::string name = format == kGaussianStyle ? "z-matrix: " : "GAMESS-UK z-matrix: ";
		for (const std::string & lines :
			 {std::string("O\nH 1 r\n"), std::string("O\nH 1\n"), std::string("Qq\n"),
			  two + "H 1 0.96 2 a\n", two + "H 1 0.96\n", two + "H 1 0.96 2\n",
			  two + "H 1 0.96 2 104.5\nH 1 0.96 2 104.5 3 d\n",
			  two + "H 1 0.96 2 104.5\nH 1 0.96 2 104.5 3\n", two + "H 1 -1.0 2 104.5\n"})
			Check(ReadZMatrix(format, lines) == -1, name + "refused: " + lines);
	}
	for (const char * lines : {"O\nH -0.96\n", "O\nH 0.96\nH 0.96\n", "O\nH\n", "O\nQq 0.96\n"})
		Check(ReadZMatrix(kMopac, lines) == -1, std::string("MOPAC z-matrix: refused: ") + lines);
}

/// Updating the values of the atom one past those in use does nothing.
static void CheckZMatrixUpdatePastEnd() {
	MOPacInternals internals(12); // room for four atoms, two in use
	internals.AddInternalCoordinate(1, 0, 0, 1.5f);
	MoleculeData data(NULL);
	Frame & frame = *data.GetCurrentFramePtr();
	for (int i = 0; i < 3; i++) frame.AddAtom(1, CPoint3D(0.0f, 0.0f, 2.0f * i));
	internals.UpdateInternalValuesAtom(&data, 2);
	Check(internals.GetValue(2, 0) == 0.0f, "an atom past the coordinates in use is not updated");
	internals.UpdateInternalValuesAtom(&data, 1);
	Check(internals.GetValue(1, 0) == 2.0f, "the last atom in use is updated");
}

/// The connections of a CML z-matrix that are in use must name an atom above
/// the line, or the z-matrix is dropped. The unused ones hold anything.
static void CheckCMLZMatrixConnections() {
	// Four atoms: the unused slots of the first three hold nonsense.
	const std::vector<long> good = {7, -1, 9, 0, 5, -3, 1, 0, 99, 2, 1, 0};
	const std::string zeros = "0 0 0 0 0 0 0 0 0 0 0 0";
	const auto read = [&zeros](const std::vector<long> & connections, MoleculeData & data) {
		std::string list;
		for (const long connection : connections) list += std::to_string(connection) + " ";
		std::string atoms = "<molecule><atomArray>";
		for (int i = 0; i < 4; i++)
			atoms += "<atom id=\"a" + std::to_string(i) + "\" elementType=\"H\" x3=\"" +
					 std::to_string(i) + "\" y3=\"0\" z3=\"0\"/>";
		return ReadCML(atoms +
						   "</atomArray></molecule><metadataList>"
						   "<metadata name=\"InternalCoordinates\">"
						   "<MOPacInternalCoordinates count=\"12\">"
						   "<array title=\"ConnectionList\">" +
						   list + "</array><array title=\"Values\">" + zeros +
						   "</array><array title=\"Types\">" + zeros +
						   "</array></MOPacInternalCoordinates></metadata></metadataList>",
					   data);
	};
	{
		MoleculeData data(NULL);
		const long status = read(good, data);
		Check(status > 0 && data.GetInternalCoordinates() &&
				  data.GetInternalCoordinates()->GetMOPacStyle(),
			  "unused connections of a z-matrix are not checked");
	}
	// Bond of the second atom, angle of the third, dihedral of the fourth.
	for (const int slot : {3, 7, 11}) {
		for (const long connection : {-1L, static_cast<long>(slot / 3), 1000000L}) {
			std::vector<long> connections = good;
			connections[slot] = connection;
			MoleculeData data(NULL);
			const long status = read(connections, data);
			Internals * internals = data.GetInternalCoordinates();
			Check(status > 0 && data.GetFrame(0)->GetNumAtoms() == 4 &&
					  !(internals && internals->GetMOPacStyle()),
				  "a z-matrix with connection " + std::to_string(connection) + " in slot " +
					  std::to_string(slot) + " is dropped");
		}
	}
}

/// A .mop file with a line that is not a whole atom, or names an atom that is
/// not above it, is refused with that line.
static void CheckMOPACConnections() {
	const std::string start = "title\n\n\n"
							  "O 0 0 0 0 0 0 0 0 0\n"
							  "H 0.96 1 0 0 0 0 1 0 0\n"
							  "H 0.96 1 104.5 1 0 0 1 2 0\n";
	const std::string fourth = "H 0.96 1 104.5 1 90 1 1 2 3\n";
	for (const char * end : {"", "\n", "\nother text\n", "0 0.0 0 0.0 0 0.0 0 0 0 0\n"}) {
		const ReadResult read = ReadAs(start + fourth + end, MOPACmopFile);
		Check(read.status == 1 && read.atoms == 4,
			  std::string("MOPAC file: four good lines are read, then \"") + end + "\"");
	}
	// Each connection of the fourth line: to atom 0, below, and to itself.
	for (const char * connections :
		 {"0 2 3", "-1 2 3", "1 0 3", "1 4 3", "1 2 0", "1 2 -1", "1 2 4"}) {
		CheckRefused(ReadAs(start + "H 0.96 1 104.5 1 90 1 " + connections + "\n", MOPACmopFile),
					 "line 7: the atom refers to an atom that is not above it",
					 std::string("MOPAC file: connections ") + connections + " are refused");
	}
	CheckRefused(ReadAs(start + "H 0.96 1 104.5 1 90 1\n", MOPACmopFile),
				 "line 7: ", "MOPAC file: a line cut short is refused");
	CheckRefused(ReadAs("title\n\n\n", MOPACmopFile), "no z-matrix",
				 "MOPAC file without atoms is refused");
}

/// Moving an atom in the list leaves a z-matrix in which every atom names different
/// atoms above it, still describes the same molecule, and keeps the connections that
/// can be kept.
static void CheckZMatrixReorder() {
	const std::vector<CPoint3D> places = {CPoint3D(0.0f, 0.0f, 0.0f),   CPoint3D(1.4f, 0.1f, 0.0f),
										  CPoint3D(2.1f, 1.3f, 0.2f),   CPoint3D(-0.6f, 0.8f, 0.5f),
										  CPoint3D(-0.5f, -0.9f, 0.4f), CPoint3D(3.2f, 1.2f, 0.9f)};
	const long atoms = static_cast<long>(places.size());
	for (long from = 0; from < atoms; from++) {
		for (long to = 0; to < atoms; to++) {
			if (from == to) continue;
			const std::string label =
				"atom " + std::to_string(from) + " moved to " + std::to_string(to) + ": ";
			MoleculeData data(NULL);
			for (long i = 0; i < atoms; i++) data.NewAtom(static_cast<int>(6 + i), places[i]);
			data.InitializeInternals();
			data.GetInternalCoordinates()->CreateMOPacInternals(3 * atoms);
			MOPacInternals & zmat = *data.GetInternalCoordinates()->GetMOPacStyle();
			zmat.GuessInit(&data);
			std::vector<std::vector<long>> before(
				atoms); // the connections of each element, as elements
			const auto element = [&data](long atom) {
				return data.GetCurrentFramePtr()->GetAtomType(atom) - 6;
			};
			for (long i = 1; i < atoms; i++)
				for (short part = 0; part < std::min(i, 3L); part++)
					before[i].push_back(element(zmat.GetConnection(i, part)));

			data.ReorderAtomList(from, to);

			std::vector<long> position(atoms);
			for (long i = 0; i < atoms; i++) position[element(i)] = i;
			bool valid = true, kept = true;
			for (long i = 1; i < atoms; i++) {
				std::vector<long> now;
				for (short part = 0; part < std::min(i, 3L); part++) {
					const long connection = zmat.GetConnection(i, part);
					valid = valid && connection >= 0 && connection < i &&
							std::find(now.begin(), now.end(), connection) == now.end();
					now.push_back(connection);
				}
				const std::vector<long> & old = before[element(i)];
				bool keep = old.size() >= now.size();
				for (std::size_t part = 0; keep && part < now.size(); part++)
					keep = position[old[part]] < i;
				for (std::size_t part = 0; keep && part < now.size(); part++)
					kept = kept && now[part] == position[old[part]];
			}
			Check(valid, label + "each atom names different atoms above it");
			Check(kept, label + "connections that are still possible are kept");
			if (!valid) continue;

			zmat.InternalsToCartesians(&data, gPreferences, 0);
			float worst = 0.0f;
			for (long i = 0; i < atoms; i++) {
				for (long j = 0; j < i; j++) {
					CPoint3D a, b;
					data.GetCurrentFramePtr()->GetAtomPosition(i, a);
					data.GetCurrentFramePtr()->GetAtomPosition(j, b);
					const float expected = (places[element(i)] - places[element(j)]).Magnitude();
					worst = std::max(worst, std::fabs((a - b).Magnitude() - expected));
				}
			}
			Check(worst < 0.01f, label + "the z-matrix gives the same molecule (off by " +
									 std::to_string(worst) + ")");
		}
	}
}

/// A z-matrix that does not cover every atom cannot place them: they stay.
static void CheckZMatrixTooShort() {
	MOPacInternals internals(6); // two atoms
	internals.AddInternalCoordinate(1, 0, 0, 1.5f);
	MoleculeData data(NULL);
	Frame & frame = *data.GetCurrentFramePtr();
	for (int i = 0; i < 3; i++) frame.AddAtom(1, CPoint3D(0.0f, 0.0f, 2.0f * i));
	long warnings = 0;
	mmp::SetLogSink([&warnings](const mmp::LogRecord & record) {
		if (record.level == mmp::LogLevel::Warning) warnings++;
	});
	internals.InternalsToCartesians(&data, gPreferences, 0);
	mmp::SetLogSink(mmp::LogSink());
	bool same = true;
	for (int i = 0; i < 3; i++) {
		CPoint3D position;
		frame.GetAtomPosition(i, position);
		same = same && position.x == 0.0f && position.y == 0.0f && position.z == 2.0f * i;
	}
	Check(same && warnings == 1, "a z-matrix with too few atoms moves none, with a warning");

	internals.SetConnection(2, 0, 1); // past the coordinates in use: must not be written
	Check(internals.GetConnection(1, 0) == 0, "a connection past those in use is not set");
}

/// The third line of a MOPAC z-matrix may leave its connections out, or give them
/// as the other lines do; an unknown element refuses it.
static void CheckMOPACThirdAtom() {
	const auto place = [](const std::string & third, bool asFile) {
		MoleculeData data(NULL);
		const std::string lines = "O 0 0 0 0 0 0 0 0 0\nH 0.96 1 0 0 0 0 1 0 0\n" + third + "\n";
		try {
			if (asFile) {
				Progress progress;
				FileReader reader(&data, gPreferences, &progress);
				TextBuffer buffer("title\n\n\n" + lines);
				reader.Read(&buffer.file, MOPACmopFile);
			} else {
				TextBuffer buffer(lines);
				data.ParseMOPACZMatrix(&buffer.file, 3, gPreferences);
			}
		} catch (const DataError &) {
			return -1;
		}
		const Frame & frame = *data.GetCurrentFramePtr();
		if (frame.GetNumAtoms() != 3) return -2;
		CPoint3D third3, other;
		frame.GetAtomPosition(2, third3);
		for (int bonded = 1; bonded <= 2; bonded++) {
			frame.GetAtomPosition(bonded - 1, other);
			if (std::fabs((third3 - other).Magnitude() - 1.1f) < 1e-3f) return bonded;
		}
		return 0;
	};
	for (const bool asFile : {false, true}) {
		const std::string name = asFile ? "MOPAC file: " : "MOPAC z-matrix: ";
		Check(place("H 1.1 1 104.5 1 0 0 1 2 0", asFile) == 1, name + "ten fields, bonded to 1");
		Check(place("H 1.1 1 104.5 1 0 0 2 1 0", asFile) == 2, name + "ten fields, bonded to 2");
		Check(place("H 1.1 1 104.5 1 0 0 2 1", asFile) == 2, name + "nine fields, bonded to 2");
		Check(place("H 1.1 1 104.5 1 1 2", asFile) == 1, name + "seven fields, bonded to 1");
		Check(place("H 1.1 1 104.5 1", asFile) == 2, name + "five fields, bonded to 2");
		Check(place("H 1.1 1 104.5 1 0 0 2", asFile) == -1, name + "eight fields are refused");
		Check(place("Qq 1.1 1 104.5 1 0 0 1 2 0", asFile) == -1,
			  name + "an unknown element is refused");
	}
}

/// Modes without all their vectors are left out of a CML file, whose reader would
/// refuse them; the rest of the molecule is written.
static void CheckCMLIncompleteModes() {
	const std::string text = "$COORD\n1 0.0 0.0 0.0\n1 0.0 0.0 1.0\n$END\n"
							 "$FREQ\na a\n100.0 200.0\n1 2 3 4 5 6\n7 8 9 10 11 12\n$END\n";
	for (const std::size_t vectors : {4, 3, 0}) {
		MoleculeData data(NULL);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		TextBuffer buffer(text);
		reader.Read(&buffer.file, MolekelFile);
		VibRec * vibs = data.GetCurrentFramePtr()->GetFrequencies();
		if (!vibs || vibs->NormMode.size() != 4) {
			Check(false, "incomplete modes: the input has two modes");
			return;
		}
		vibs->NormMode.resize(vectors);
		vibs->NormMode.shrink_to_fit();
		vibs->Intensities.assign(1, 5.0f); // one of two
		const std::string cml = Written([&data](BufferFile & file) {
			data.WriteCMLFile(&file, gPreferences, NULL, true, true);
		});
		MoleculeData copy(NULL);
		TextBuffer written(cml);
		const long status = copy.OpenCMLFile(&written.file, gPreferences, NULL, &progress, false);
		const VibRec * copied = copy.GetCurrentFramePtr()->GetFrequencies();
		Check(status > 0 && copy.GetCurrentFramePtr()->GetNumAtoms() == 2 &&
				  (copied != NULL) == (vectors == 4) && (!copied || copied->Intensities.empty()),
			  "CML of two modes with " + std::to_string(vectors) + " of 4 vectors");
	}
}

/// A log is read once GAMESS reports the end of the run, normal or not, and
/// refused without that line: it may lack results or geometries.
static void CheckCutLog(const std::string & src) {
	const std::string log = ReadText(src + "/tests/golden/inputs/gamess/exam01.log");
	const size_t end = log.find(" EXECUTION OF GAMESS TERMINATED NORMALLY");
	Check(end != std::string::npos, "exam01.log ends normally");
	if (end == std::string::npos) return;
	const std::string body = log.substr(0, end);
	Check(ReadAs(log, kGAMESSlogType).status == 1, "a complete log is read");
	Check(ReadAs(body + kLogEnd, kGAMESSlogType).status == 1, "the log of a failed run is read");
	std::string script;
	for (int i = 0; i < 5000; i++) script += "----- the job script's own output\n";
	Check(ReadAs(log + script, kGAMESSlogType).status == 1, "output after the end is no matter");
	const std::string lines = std::to_string(std::count(body.begin(), body.end(), '\n'));
	CheckRefused(ReadAs(body, kGAMESSlogType), "stops at line " + lines + ",",
				 "a log without its end is refused");
	CheckRefused(ReadAs(log.substr(0, end / 2), kGAMESSlogType), "before GAMESS reports the end",
				 "a log cut in half is refused");

	std::string damaged = log;
	const size_t coordinates = damaged.find("COORDINATES (BOHR)");
	const size_t atom = damaged.find("-1.6872904675", coordinates);
	Check(coordinates != std::string::npos && atom != std::string::npos,
		  "exam01.log has a hydrogen");
	if (atom == std::string::npos) return;
	damaged.replace(atom, 13, "*************");
	CheckRefused(ReadAs(damaged, kGAMESSlogType), "atom 2 of 3 cannot be read",
				 "a log with a damaged atom is refused");
}

/// Damage to the atoms, bonds or counts of the simple formats, by line.
static void CheckDamagedAtoms() {
	const std::string xyz = "2\ntitle\nH 0 0 0\nH 0 0 0.74\n";
	const std::string mol = "title\n\n\n  2  1\n"
							"    0.0000    0.0000    0.0000 H\n"
							"    0.0000    0.0000    0.7400 H\n  1  2  1\n";
	const std::string pdb = "ATOM      1  O   HOH A   1       0.000   0.000   0.000\n"
							"ATOM      2  H1  HOH A   1       0.000   0.000   0.960\n";
	const std::string molden = "[Molden Format]\n[GEOMETRIES] XYZ\n" + xyz + xyz;
	const std::string molplt = "NATOMS=2 NBONDS=1\ntitle\nH 0.0 0.0 0.0\nH 0.0 0.0 0.7\n"
							   "BONDATOMS 1 2\n";
	const std::string data = " $CONTRL COORD=CART $END\n $DATA\ntitle\nC1\n"
							 "H 1.0 0.0 0.0 0.0\nH 1.0 0.0 0.0 0.74\n";
	const struct {
		const char * name;
		TextFileType type;
		std::string text;
		long atoms;
	} good[] = {
		{"XYZ", kXYZType, xyz + xyz, 2},
		{"XYZ with a blank line at the end", kXYZType, xyz + "\n", 2},
		{"XYZ with a blank line between structures", kXYZType, xyz + "\n1\n\nH 0 0 0\n", 1},
		{"MOL", kMDLMolFile, mol, 2},
		{"PDB", kPDBType, pdb, 2},
		{"PDB with a pseudo atom", kPDBType,
		 pdb + "ATOM      3  QX  HOH A   1       0.000   0.000   0.500\n", 2},
		{"MolDen", MolDenFile, molden, 2},
		{"MolPlt", kMolType, molplt, 2},
		{"$DATA", kGAMESSInputType, data + " $END\n", 2},
		{"$DATA with a blank line", kGAMESSInputType, data + "\n $END\n", 2},
		{"$DATA with a basis set in it", kGAMESSInputType,
		 " $CONTRL COORD=CART $END\n $DATA\ntitle\nC1\nH 1.0 0.0 0.0 0.0\nS 1\n1 1.0 1.0\n\n"
		 "H 1.0 0.0 0.0 0.74\nSTO 3\n\n $END\n",
		 2},
	};
	for (const auto & c : good) {
		const ReadResult read = ReadAs(c.text, c.type);
		Check(read.status == 1 && read.atoms == c.atoms,
			  std::string(c.name) + " is read: " + read.why);
	}
	const struct {
		const char * name;
		TextFileType type;
		std::string text;
		const char *from, *to, *why;
	} bad[] = {
		{"XYZ: a coordinate", kXYZType, xyz + xyz, "0 0 0.74\n", "0 x 0.74\n", "line 4: "},
		{"XYZ: an element", kXYZType, xyz, "H 0 0 0.74", "Qq 0 0 0.74", "line 4: "},
		{"XYZ: more atoms than counted", kXYZType, xyz + xyz, "0.74\n2", "0.74\nH 0 0 2\n2",
		 "line 5: "},
		{"XYZ: fewer atoms than counted", kXYZType, xyz + xyz, "H 0 0 0\n", "", "line 4: "},
		{"MOL: a coordinate", kMDLMolFile, mol, "0.7400", "x.xxxx", "line 6: "},
		{"MOL: a bond", kMDLMolFile, mol, "  1  2  1", "  1  9  1", "line 7: "},
		{"PDB: a coordinate", kPDBType, pdb, "0.960", "xxxxx", "line 2: "},
		{"MolDen: a coordinate", MolDenFile, molden, "0.74", "x", "line 6: "},
		{"MolPlt: a bond", kMolType, molplt, "ATOMS 1 2", "ATOMS 1 9", "line 5: "},
		{"$DATA: a coordinate", kGAMESSInputType, data + " $END\n", "0.0 0.74", "0.0", "line 6: "},
		{"$DATA: a coordinate, with a blank line", kGAMESSInputType, data + "\n $END\n", "0.0 0.74",
		 "0.74", "line 6: "},
		{"$DATA: no end", kGAMESSInputType, data, "title", "title", "no $END"},
	};
	for (const auto & c : bad) {
		std::string text = c.text;
		Check(Replace(text, c.from, c.to), std::string(c.name) + ": there is something to damage");
		CheckRefused(ReadAs(text, c.type), c.why, std::string(c.name) + " is refused");
	}
}

/// Appending a damaged file adds none of its frames to the open molecule.
static void CheckFailedAppend(const std::string & src) {
	const std::string irc = ReadText(src + "/samples/sample.irc");
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	TextBuffer first(irc);
	Check(reader.Read(&first.file, kGAMESSIRCType) == 1, "sample.irc is read");
	const Frame * const current = data.GetCurrentFramePtr();
	const std::vector<long> before = CoreAccess::IRCPoints(data);

	std::string damaged = irc;
	Check(Replace(damaged, "POINT=   3", "POINT=   x"), "damage the third point");
	TextBuffer second(damaged);
	bool refused = false;
	try { // the other side of the path, so that its points go before those there
		reader.Read(&second.file, kGAMESSIRCType, true, -1);
	} catch (const DataError &) {
		refused = true;
	}
	Check(refused && CoreAccess::IRCPoints(data) == before && data.GetCurrentFramePtr() == current,
		  "a damaged file that is appended leaves the molecule as it was");
	TextBuffer third(irc);
	Check(reader.Read(&third.file, kGAMESSIRCType, true, -1) == 1 &&
			  data.GetNumFrames() == 2 * static_cast<long>(before.size()),
		  "and an undamaged one can still be appended");
}

/// The largest change of a distance between two atoms from places to the frame of data.
static float LargestDistanceChange(const MoleculeData & data,
								   const std::vector<CPoint3D> & places) {
	const Frame & frame = *data.GetCurrentFramePtr();
	if (frame.GetNumAtoms() != static_cast<long>(places.size())) return 1.0e10f;
	float largest = 0.0f;
	for (std::size_t i = 0; i < places.size(); i++) {
		for (std::size_t j = 0; j < i; j++) {
			CPoint3D a, b;
			frame.GetAtomPosition(static_cast<long>(i), a);
			frame.GetAtomPosition(static_cast<long>(j), b);
			const float now = (a - b).Magnitude();
			largest = std::max(largest, std::fabs(now - (places[i] - places[j]).Magnitude()));
		}
	}
	return largest;
}

/// The z-matrix guessed for the atoms of data.
static MOPacInternals & GuessedZMatrix(MoleculeData & data) {
	data.InitializeInternals();
	data.GetInternalCoordinates()->CreateMOPacInternals(3 * data.GetMaximumAtomCount());
	MOPacInternals & zmat = *data.GetInternalCoordinates()->GetMOPacStyle();
	zmat.GuessInit(&data);
	return zmat;
}

/// Atoms whose reference atoms lie in a line keep their places when a value above
/// them changes: propyne, along each axis.
static void CheckZMatrixLinear() {
	for (int along = 0; along < 3; along++) {
		// The carbon chain, its hydrogen and the methyl group; stretch moves all but atom 1
		// and its hydrogen.
		const auto propyne = [along](float stretch) {
			const float s = stretch;
			std::vector<CPoint3D> places = {
				CPoint3D(0.0f, 0.0f, 0.0f),          CPoint3D(0.0f, 0.0f, 1.2f + s),
				CPoint3D(0.0f, 0.0f, 2.66f + s),     CPoint3D(0.0f, 0.0f, -1.06f),
				CPoint3D(1.02f, 0.0f, 3.03f + s),    CPoint3D(-0.51f, 0.883f, 3.03f + s),
				CPoint3D(-0.51f, -0.883f, 3.03f + s)};
			for (CPoint3D & p : places)
				if (along != 2) p = along ? CPoint3D(p.y, p.z, p.x) : CPoint3D(p.z, p.x, p.y);
			return places;
		};
		const std::string label = "propyne along axis " + std::to_string(along) + ": ";
		const int elements[] = {6, 6, 6, 1, 1, 1, 1};
		for (long changed = 0; changed < 7; changed++) {
			MoleculeData data(NULL);
			const std::vector<CPoint3D> places = propyne(0.0f);
			for (std::size_t i = 0; i < places.size(); i++) data.NewAtom(elements[i], places[i]);
			GuessedZMatrix(data).InternalsToCartesians(&data, gPreferences, changed);
			const float change = LargestDistanceChange(data, places);
			Check(change < 0.005f, label + "placing the atoms from " + std::to_string(changed) +
									   " again keeps the molecule (off by " +
									   std::to_string(change) + ")");
		}
		MoleculeData data(NULL);
		const std::vector<CPoint3D> places = propyne(0.0f);
		for (std::size_t i = 0; i < places.size(); i++) data.NewAtom(elements[i], places[i]);
		MOPacInternals & zmat = GuessedZMatrix(data);
		// All three methyl hydrogens on the line of carbons, so none has a dihedral
		for (long atom = 4; atom < 7; atom++) {
			zmat.SetConnection(atom, 0, 2);
			zmat.SetConnection(atom, 1, 1);
			zmat.SetConnection(atom, 2, 0);
		}
		zmat.CartesiansToInternals(&data);
		zmat.SetValue(1, 0, 1.25f);
		zmat.InternalsToCartesians(&data, gPreferences, 1);
		const float change = LargestDistanceChange(data, propyne(0.05f));
		Check(change < 0.005f, label + "a longer first bond moves the rest along (off by " +
								   std::to_string(change) + ")");
	}
}

/// Every atom added to a z-matrix gets three different reference atoms, whatever the number
/// of atoms was when the z-matrix was made, and also after an undo took atoms away.
static void CheckZMatrixGrows() {
	const std::vector<CPoint3D> places = {CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(0.9f, 0.0f, 0.0f),
										  CPoint3D(1.8f, 0.5f, 0.3f), CPoint3D(2.7f, 2.0f, 0.6f),
										  CPoint3D(3.6f, 2.1f, -0.4f)};
	const auto good = [](MOPacInternals & zmat, long atom) {
		const long a = zmat.GetConnection(atom, 0), b = zmat.GetConnection(atom, 1),
				   c = zmat.GetConnection(atom, 2);
		return a != b && a != c && b != c && zmat.GetValue(atom, 0) > 0.5f;
	};
	for (std::size_t start = 0; start <= places.size(); start++) {
		MoleculeData data(NULL);
		for (std::size_t i = 0; i < start; i++) data.NewAtom(1, places[i]);
		MOPacInternals & zmat = GuessedZMatrix(data);
		for (std::size_t i = start; i < places.size(); i++) data.NewAtom(1, places[i]);
		const std::string label = "z-matrix made with " + std::to_string(start) + " atoms: ";
		Check(good(zmat, 3) && good(zmat, 4), label + "the atoms added have reference atoms");
		zmat.SetValue(4, 0, 2.0f);
		zmat.InternalsToCartesians(&data, gPreferences, 4);
		zmat.CartesiansToInternals(&data);
		Check(std::fabs(zmat.GetValue(4, 0) - 2.0f) < 1.0e-4f, label + "a length can be set");
	}
	MoleculeData data(NULL);
	for (const CPoint3D & place : places) data.NewAtom(1, place);
	MOPacInternals & zmat = GuessedZMatrix(data);
	data.GetCurrentFramePtr()->DeleteAtom(4); // as an undo does: the z-matrix is not told
	data.GetCurrentFramePtr()->DeleteAtom(3);
	data.NewAtom(1, places[4]);
	Check(good(zmat, 3) &&
			  std::fabs(zmat.GetValue(3, 0) - (places[4] - places[2]).Magnitude()) < 1.0e-4f,
		  "an atom added after an undo has its own coordinates");
}

/// Dummy atoms of a z-matrix place the others and are then left out.
static void CheckZMatrixDummies() {
	// Formaldehyde: C, O and two hydrogens in the yz plane.
	const double angle = 121.5 * std::acos(-1.0) / 180.0;
	const float y = static_cast<float>(1.1 * std::sin(angle));
	const float z = static_cast<float>(1.1 * std::cos(angle));
	const std::vector<CPoint3D> places = {CPoint3D(0.0f, 0.0f, 1.2f), CPoint3D(0.0f, 0.0f, 0.0f),
										  CPoint3D(0.0f, y, z), CPoint3D(0.0f, -y, z)};
	const auto read = [](ZMatrixFormat format, const std::string & lines, MoleculeData & data) {
		const std::string text = format == kGaussianStyle ? lines + " $END\n"
								 : format == kGamessUK    ? "ZMAT\n" + lines + "END\n"
														  : lines;
		TextBuffer buffer(text);
		const long count = std::count(lines.begin(), lines.end(), '\n');
		if (format == kGaussianStyle)
			data.ParseZMatrix(&buffer.file, count, gPreferences);
		else if (format == kGamessUK)
			data.ParseGAMESSUKZMatrix(&buffer.file, gPreferences);
		else
			data.ParseMOPACZMatrix(&buffer.file, count, gPreferences);
	};
	const auto check = [&places](MoleculeData & data, const std::string & label) {
		const Frame & frame = *data.GetCurrentFramePtr();
		const float change = LargestDistanceChange(data, places);
		Check(change < 0.001f, label + "the other atoms are where the dummy put them (off by " +
								   std::to_string(change) + ")");
		if (frame.GetNumAtoms() != 4) return;
		Check(frame.GetAtomType(0) == 8 && frame.GetAtomType(1) == 6 && frame.GetAtomType(2) == 1 &&
				  frame.GetAtomType(3) == 1,
			  label + "the elements are right");
		MOPacInternals & zmat = *data.GetInternalCoordinates()->GetMOPacStyle();
		zmat.InternalsToCartesians(&data, gPreferences, 0);
		const float again = LargestDistanceChange(data, places);
		Check(again < 0.001f, label + "its z-matrix without the dummy gives the same molecule");
	};
	for (const char * name : {"X", "x1", "XX", "Bq", "BQ2"}) {
		const std::string dummy(name);
		const std::string middle = "O\nC 1 1.2\n" + dummy +
								   " 2 1.0 1 90.0\nH 2 1.1 1 121.5 3 90.0\n"
								   "H 2 1.1 1 121.5 3 -90.0\n";
		const std::string first = dummy + "\nC 1 1.0\nO 2 1.2 1 90.0\nH 2 1.1 3 121.5 1 90.0\n"
										  "H 2 1.1 3 121.5 1 -90.0\n";
		for (const ZMatrixFormat format : {kGaussianStyle, kGamessUK}) {
			const std::string label =
				std::string(format == kGamessUK ? "GAMESS-UK " : "") + "z-matrix, dummy " + dummy;
			MoleculeData data(NULL);
			read(format, middle, data);
			check(data, label + ": ");
			MoleculeData other(NULL);
			read(format, first, other);
			Frame & frame = *other.GetCurrentFramePtr();
			Check(frame.GetNumAtoms() == 4 && frame.GetAtomType(0) == 6,
				  label + " as the first atom is left out");
			if (frame.GetNumAtoms() != 4) continue;
			other.ReorderAtomList(0, 1); // the oxygen first, as in places
			check(other, label + " first: ");
		}
	}
	MoleculeData mopac(NULL);
	read(kMopac,
		 "O\nC 1.2\nXX 1.0 1 90.0 1 0 0 2 1\nH 1.1 1 121.5 1 90.0 1 2 1 3\n"
		 "H 1.1 1 121.5 1 -90.0 1 2 1 3\n",
		 mopac);
	check(mopac, "MOPAC z-matrix, dummy XX: ");
	MoleculeData xenon(NULL);
	read(kGaussianStyle, "Xe\nF 1 1.95\n", xenon);
	Check(xenon.GetCurrentFramePtr()->GetNumAtoms() == 2 &&
			  xenon.GetCurrentFramePtr()->GetAtomType(0) == 54,
		  "Xe in a z-matrix is still xenon");
}

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory>\n", argv[0]);
		return 2;
	}
	Check(LoadTestPreferences(argv[1]), "default preferences read");
	const std::string src(argv[2]);
	CheckIRC(src);
	CheckDRC();
	CheckVibrations(src);
	CheckBasis(src);
	CheckMKL();
	CheckLocalized(src);
	CheckGVB(src);
	CheckUnknownCMLElement();
	CheckCMLSelfClosing();
	CheckCMLEmptyArrays();
	CheckCMLUnknownInputArray();
	CheckCML1Bonds();
	CheckCMLEmptyFragment();
	CheckCMLZMatrix();
	CheckCMLFragmentIdCount();
	CheckCMLShortAtomIds();
	CheckCMLShortBondOrders();
	CheckCMLShortRotationMatrix();
	CheckCMLOrbitalCounts();
	CheckCMLBasisCounts();
	CheckCMLGradientRows();
	CheckCMLModeCounts();
	CheckFrequencyLineEnd();
	CheckMKLModes();
	CheckCurrentMode();
	CheckZMatrixConnections();
	CheckZMatrixCapacity();
	CheckExportModes();
	CheckCurrentModeRead();
	CheckMKLExtraModes();
	CheckEmptyFrequency();
	CheckZMatrixHalfReadAtom();
	CheckZMatrixUpdatePastEnd();
	CheckCMLZMatrixConnections();
	CheckMOPACConnections();
	CheckZMatrixReorder();
	CheckZMatrixTooShort();
	CheckZMatrixLinear();
	CheckZMatrixGrows();
	CheckZMatrixDummies();
	CheckMOPACThirdAtom();
	CheckCMLIncompleteModes();
	CheckCutLog(src);
	CheckDamagedAtoms();
	CheckFailedAppend(src);
	return gFailures ? 1 : 0;
}
