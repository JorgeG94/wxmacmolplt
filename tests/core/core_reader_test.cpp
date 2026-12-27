/*
 * Reads files with the core library alone (no app, no renderer, no UI)
 * and checks a few results against the golden dumps' values. Building this
 * test is what keeps libmacmolplt usable on its own: a core change that
 * needs app code fails to link here.
 *
 * Usage: core_reader_test <MacMolPlt.Prefs.xml> <source directory>
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Gradient.h"
#include "Internals.h"
#include "Prefs.h"
#include "BasisSet.h"
#include "Messages.h"
#include "Progress.h"
#include "BFiles.h"
#include "FileReader.h"
#include "Scene.h"
#include "MyTypes.h"
#include "GlobalExceptions.h"
#include "OrbitalsInternal.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <memory>
#include <new>
#include <string>
#include <type_traits>
#include <vector>

static int gFailures = 0;

class SceneBuilderTestAccess {
public:
	static void HideAtom(Frame & frame, long atomId) {
		frame.Atoms[atomId].SetInvisibility(true);
	}
	static bool IsMMAtom(const Frame & frame, long atomId) {
		return frame.Atoms[atomId].IsSIMOMMAtom();
	}
};

static void Check(bool ok, const std::string & what) {
	printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static void CheckLineBackups() {
	for (const std::string & eol : {std::string("\n"), std::string("\r\n"), std::string("\r")}) {
		std::string text = "alpha" + eol + "bravo" + eol + "charlie";
		BufferFile buffer(text.data(), static_cast<long>(text.size()));
		const FileOffset last = static_cast<FileOffset>(text.find("charlie"));
		buffer.SetFilePos(last + 2);
		buffer.BackupnLines(0);
		Check(buffer.GetFilePos() == last, "back up to current line");
		buffer.SetFilePos(last + 2);
		buffer.BackupnLines(1);
		Check(buffer.GetFilePos() == static_cast<FileOffset>(text.find("bravo")),
			  "back up to previous line");
		buffer.SetFilePos(last + 2);
		buffer.BackupnLines(9);
		Check(buffer.GetFilePos() == 0, "back up to beginning of file");
	}

	std::string trailing = "alpha\r\n\r\ncharlie\r\n";
	BufferFile trailingBuffer(trailing.data(), static_cast<long>(trailing.size()));
	trailingBuffer.SetFilePos(static_cast<FileOffset>(trailing.find("charlie")));
	char line[kMaxLineLength];
	trailingBuffer.GetLine(line);
	trailingBuffer.BackupnLines(0);
	Check(trailingBuffer.GetFilePos() == static_cast<FileOffset>(trailing.size()),
		  "back up at end of a CRLF-terminated file");
	trailingBuffer.BackupnLines(1);
	Check(trailingBuffer.GetFilePos() == static_cast<FileOffset>(trailing.find("charlie")),
		  "back up from end of file");
	trailingBuffer.BackupnLines(1);
	Check(trailingBuffer.GetFilePos() == 7, "back up to an empty CRLF line");

	std::string text(kBufferSize - 1, 'a');
	text += "\r\nbravo\r\ncharlie";
	struct Closer { void operator()(FILE * f) const { fclose(f); } };
	std::unique_ptr<FILE, Closer> file(tmpfile());
	if (!file) {
		Check(false, "create temporary file for buffer boundary test");
		return;
	}
	if (fwrite(text.data(), 1, text.size(), file.get()) != text.size() ||
			fflush(file.get()) != 0) {
		Check(false, "write temporary file for buffer boundary test");
		return;
	}
	BufferFile buffer(file.get(), false);
	buffer.SetFilePos(kBufferSize);
	buffer.BackupnLines(0);
	Check(buffer.GetFilePos() == kBufferSize + 1,
		  "back up at a CRLF split between buffers");
	buffer.SetFilePos(static_cast<FileOffset>(text.find("charlie") + 2));
	buffer.BackupnLines(1);
	Check(buffer.GetFilePos() == static_cast<FileOffset>(text.find("bravo")),
		  "back up across a CRLF buffer boundary");
}

/// The constructor's allocations must not leak when it throws; the leak itself
/// is visible only under AddressSanitizer, here we check the exception.
static void CheckEmptyFileBufferThrows() {
	struct Closer { void operator()(FILE * f) const { fclose(f); } };
	std::unique_ptr<FILE, Closer> file(tmpfile());
	if (!file) {
		Check(false, "create temporary file for empty buffer test");
		return;
	}
	bool threwDataError = false;
	try {
		BufferFile buffer(file.get(), false);
	} catch (const DataError &) {
		threwDataError = true;
	}
	Check(threwDataError, "BufferFile on an empty file throws DataError");
}

/// Line ends are one terminator whether LF, CR or CRLF, also when the CR is the
/// last byte of the loaded buffer and the LF is the first of the next block.
static void CheckLineEndingsAcrossBufferBoundary() {
	struct Closer { void operator()(FILE * f) const { fclose(f); } };
	for (const std::string & eol : {std::string("\n"), std::string("\r\n"), std::string("\r")}) {
		std::string text(kBufferSize - 1, 'a');	// the first terminator starts at the last byte of the buffer
		text += eol + "bravo" + eol + eol + "delta";
		const std::string name = eol == "\n" ? "LF" : (eol == "\r" ? "CR" : "CRLF");
		std::unique_ptr<FILE, Closer> file(tmpfile());
		if (!file || fwrite(text.data(), 1, text.size(), file.get()) != text.size() ||
				fflush(file.get()) != 0) {
			Check(false, "write temporary file for " + name + " line ending test");
			continue;
		}
		const FileOffset bravo = static_cast<FileOffset>(text.find("bravo"));
		const FileOffset blank = bravo + 5 + static_cast<FileOffset>(eol.size());
		const FileOffset delta = static_cast<FileOffset>(text.find("delta"));

		BufferFile skipper(file.get(), false);
		skipper.SkipnLines(1);
		Check(skipper.GetFilePos() == bravo, name + " skip one line across the buffer end");
		skipper.SetFilePos(0);
		skipper.SkipnLines(3);
		Check(skipper.GetFilePos() == delta, name + " skip three lines across the buffer end");

		BufferFile finder(file.get(), false);
		Check(finder.FindBlankLine() == blank, name + " find blank line after a boundary line end");
		Check(finder.GetFilePos() == 0, name + " find blank line restores the position");

		BufferFile counter(file.get(), false);
		Check(counter.GetNumLines(-1) == 4, name + " count lines across the buffer end");
	}
}

/// Reads path the way MolDisplayWin::OpenFile does for these types.
static bool Read(const std::string & path, MoleculeData & data) {
	FILE * f = fopen(path.c_str(), "rb");
	if (!f) return false;
	long result = 0;
	{
		BufferFile buffer(f, false);
		Progress progress;
		FileReader reader(&data, gPreferences, &progress);
		bool molden = path.size() > 7 && path.compare(path.size() - 7, 7, ".molden") == 0;
		if (molden) result = reader.Read(&buffer, MolDenFile, false, 1, 0.0f);
		else switch (buffer.GetFileType(path.c_str())) {
			case kGAMESSlogType:	result = reader.OpenGAMESSlog(&buffer, false, 1, 0.0f); break;
			case kGAMESSInputType:	result = reader.OpenGAMESSInput(&buffer); break;
			case kXYZType:			result = reader.OpenXYZFile(&buffer); break;
			case kPDBType:			result = reader.OpenPDBFile(&buffer); break;
			case kMDLMolFile:		result = reader.OpenMDLMolFile(&buffer); break;
			default: break;
		}
		if (reader.Aborted()) result = 0;
	}
	fclose(f);
	return result > 0;
}


/// Writes `data` as CML to a temporary file and reads it back into `copy`.
static bool CMLRoundTrip(MoleculeData & data, MoleculeData & copy) {
	std::string path = std::string("core_reader_test_cml_roundtrip.cml");
	FILE * out = fopen(path.c_str(), "wb");
	if (!out) return false;
	{
		BufferFile buffer(out, true);
		data.WriteCMLFile(&buffer, gPreferences, NULL, true, true);
	}
	fclose(out);
	FILE * in = fopen(path.c_str(), "rb");
	if (!in) return false;
	long result = 0;
	{
		BufferFile buffer(in, false);
		Progress progress;
		result = copy.OpenCMLFile(&buffer, gPreferences, NULL, &progress, false);
	}
	fclose(in);
	remove(path.c_str());
	return result > 0;
}

/// A gradient written to CML must come back: vectors, RMS and maximum.
static void CheckCMLGradientRoundTrip(const std::string & path, long frameIndex) {
	MoleculeData data(NULL);
	MoleculeData copy(NULL);
	if (!Read(path, data) || !CMLRoundTrip(data, copy)) {
		Check(false, "CML round trip reads: " + path);
		return;
	}
	data.SetCurrentFrame(frameIndex > 0 ? frameIndex : data.GetNumFrames());
	copy.SetCurrentFrame(frameIndex > 0 ? frameIndex : copy.GetNumFrames());
	Frame * a = data.GetCurrentFramePtr();
	Frame * b = copy.GetCurrentFramePtr();
	Check(a && b && a->GradientVectorAvailable(), "CML round trip source has gradient: " + path);
	if (!a || !b) return;
	Check(b->GradientVectorAvailable(), "CML gradient vectors survive a round trip: " + path);
	Check(b->HasRMSGradient() && b->HasMaxGradient(),
		  "CML gradient summary survives a round trip: " + path);
	Check(std::fabs(a->GetRMSGradient() - b->GetRMSGradient()) <= 1e-5 * a->GetRMSGradient(),
		  "CML gradient RMS keeps its value: " + path);
	Check(std::fabs(a->GetMaxGradient() - b->GetMaxGradient()) <= 1e-5 * a->GetMaxGradient(),
		  "CML gradient maximum keeps its value: " + path);
	bool same = b->GradientVectorAvailable();
	for (long i = 0; same && i < a->GetNumAtoms(); i++) {
		CPoint3D ga, gb;
		same = a->RetrieveAtomGradient(i, ga) && b->RetrieveAtomGradient(i, gb) &&
			std::fabs(ga.x - gb.x) <= 1e-5 * std::fabs(ga.x) + 1e-12 &&
			std::fabs(ga.y - gb.y) <= 1e-5 * std::fabs(ga.y) + 1e-12 &&
			std::fabs(ga.z - gb.z) <= 1e-5 * std::fabs(ga.z) + 1e-12;
	}
	Check(same, "CML gradient vectors keep their values: " + path);
}

/// Checks the gradient of frame `frameIndex` (1-based, -1 for the last).
static void CheckGradientSummary(const std::string & path, long frameIndex,
								 double rms, double maximum) {
	MoleculeData data(NULL);
	if (!Read(path, data)) {
		Check(false, "gradient summary input reads: " + path);
		return;
	}
	data.SetCurrentFrame(frameIndex > 0 ? frameIndex : data.GetNumFrames());
	Frame * frame = data.GetCurrentFramePtr();
	Check(frame && frame->GradientVectorAvailable(), "gradient vectors read: " + path);
	if (!frame) return;
	Check(frame->HasRMSGradient() && frame->HasMaxGradient(),
		  "gradient summary is available: " + path);
	char expected[64];
	snprintf(expected, sizeof expected, "%.6g", rms);
	Check(std::fabs(frame->GetRMSGradient() - rms) <= 1e-6 * rms + 1e-12,
		  std::string("gradient RMS is ") + expected + ": " + path);
	snprintf(expected, sizeof expected, "%.6g", maximum);
	Check(std::fabs(frame->GetMaxGradient() - maximum) <= 1e-6 * maximum + 1e-12,
		  std::string("gradient maximum is ") + expected + ": " + path);
}

/// A BufferFile over memory that ends exactly at the last character, so that
/// reading one byte too far is a heap overflow the sanitizers see.
static void CheckLastLineWithoutNewline() {
	for (const std::string & text : {std::string("alpha\nbravo"), std::string("alpha\r\nbravo"),
									 std::string("alpha\n\n"), std::string("alpha\r")}) {
		std::vector<char> copy(text.begin(), text.end());
		BufferFile skipper(copy.data(), static_cast<long>(copy.size()));
		try {
			skipper.SkipnLines(2);	// to or past the end of the data, with no newline after the last line
		} catch (const FileError &) {	// asking for more lines than there are is an error, not a crash
		}
		Check(skipper.GetFilePos() <= static_cast<FileOffset>(copy.size()) + 1,
			  "skip lines up to the end of an unterminated file");
		BufferFile finder(copy.data(), static_cast<long>(copy.size()));
		finder.FindBlankLine();
		Check(finder.GetFilePos() == 0, "find blank line in an unterminated file leaves the position");
	}
}

/// Reads a copy of `path` cut to `percent` of its length; the reader must
/// neither crash nor read outside its buffers. The result is not checked.
static void CheckTruncatedRead(const std::string & path, int percent) {
	std::ifstream in(path, std::ios::binary);
	std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
	content.resize(content.size() * percent / 100);
	std::string name = path.substr(path.rfind('/') + 1);
	std::string cut = "core_reader_test_cut_" + name;
	{
		std::ofstream out(cut, std::ios::binary);
		out.write(content.data(), static_cast<std::streamsize>(content.size()));
	}
	MoleculeData data(NULL);
	bool read = false;
	try {
		read = Read(cut, data);
	} catch (const DataError &) {	// the app reports these to the user; a crash is the failure
	} catch (const FileError &) {
	} catch (const MemoryError &) {
	}
	std::remove(cut.c_str());
	Check(true, name + " cut to " + std::to_string(percent) + "% reads without crashing (" +
				(read ? "partial result" : "rejected") + ")");
}

/// ReSize keeps the first min(old, new) orbitals and releases what it drops.
static void CheckOrbitalResize() {
	const long nBasis = 4;
	auto filled = [&](long nAlpha, long nBeta) {
		std::unique_ptr<OrbitalRec> orbs(new OrbitalRec(nAlpha, nBeta, nBasis));
		for (long i = 0; i < nAlpha * nBasis; i++) orbs->Vectors[i] = static_cast<float>(i);
		for (long i = 0; i < nAlpha; i++) {
			orbs->Energy[i] = 10.0f + static_cast<float>(i);
			orbs->SymType[i] = std::string(1, static_cast<char>('A' + i)) + "1";
		}
		for (long i = 0; i < nBeta * nBasis; i++) orbs->VectorsB[i] = 100.0f + static_cast<float>(i);
		for (long i = 0; i < nBeta; i++) orbs->EnergyB[i] = 200.0f + static_cast<float>(i);
		return orbs;
	};
	auto alphaKept = [&](const OrbitalRec & orbs, long n) {
		for (long i = 0; i < n * nBasis; i++)
			if (orbs.Vectors[i] != static_cast<float>(i)) return false;
		for (long i = 0; i < n; i++)
			if (orbs.Energy[i] != 10.0f + static_cast<float>(i) || orbs.SymType[i][0] != 'A' + i)
				return false;
		return true;
	};
	auto betaKept = [&](const OrbitalRec & orbs, long n) {
		for (long i = 0; i < n * nBasis; i++)
			if (orbs.VectorsB[i] != 100.0f + static_cast<float>(i)) return false;
		for (long i = 0; i < n; i++)
			if (orbs.EnergyB[i] != 200.0f + static_cast<float>(i)) return false;
		return true;
	};

	std::unique_ptr<OrbitalRec> orbs = filled(3, 3);
	orbs->ReSize(5, 6);
	Check(orbs->NumAlphaOrbs == 5 && orbs->NumBetaOrbs == 6 && alphaKept(*orbs, 3) && betaKept(*orbs, 3),
		  "orbitals resized up keep the existing alpha and beta orbitals");
	orbs->ReSize(2, 1);
	Check(orbs->NumAlphaOrbs == 2 && orbs->NumBetaOrbs == 1 && alphaKept(*orbs, 2) && betaKept(*orbs, 1),
		  "orbitals resized down keep the first alpha and beta orbitals");
	orbs->ReSize(2, 0);
	Check(orbs->VectorsB.empty() && orbs->EnergyB.empty() && orbs->SymTypeB.empty() && alphaKept(*orbs, 2),
		  "orbitals resized to no beta orbitals drop the beta arrays");
	orbs->ReSize(0, 0);
	Check(orbs->Vectors.empty() && orbs->Energy.empty() && orbs->SymType.empty(),
		  "orbitals resized to nothing drop all arrays");

	// A set made without beta orbitals has no beta arrays to copy from, and no
	// beta energies to resize.
	orbs = filled(3, 0);
	orbs->ReSize(3, 2);
	Check(orbs->NumBetaOrbs == 2 && !orbs->VectorsB.empty() && alphaKept(*orbs, 3),
		  "orbitals gain beta orbitals without a beta source");
}

// An OrbitalRec owns its arrays and its AO density; it is moved or exchanged, never copied.
static_assert(!std::is_copy_constructible<OrbitalRec>::value, "OrbitalRec owns its AODensity uniquely");

// The gradient and the internal coordinates are cloned explicitly (Internals(Internals *)),
// never copied; the full build proves nothing copies them.
static_assert(!std::is_copy_constructible<GradientData>::value, "GradientData is never copied");
static_assert(!std::is_copy_constructible<MOPacInternals>::value, "MOPacInternals is cloned through its pointer constructor");
static_assert(!std::is_copy_constructible<Internals>::value, "Internals owns its styles uniquely");

/// Exchange, occupancy and label operations on the container-backed arrays.
static void CheckOrbitalOwnership() {
	OrbitalRec orbs(2, 1, 3);
	Check(orbs.Vectors.size() == 6 && orbs.Energy.size() == 2 && orbs.SymType.size() == 2 &&
			  orbs.VectorsB.size() == 3 && orbs.EnergyB.size() == 1 && orbs.SymTypeB.size() == 1 &&
			  orbs.OrbOccupation.empty() && orbs.Label.empty() && !orbs.TotalAODensity,
		  "a new orbital set sizes its alpha and beta arrays and nothing else");
	orbs.Vectors[5] = 5.0f;
	orbs.VectorsB[2] = 7.0f;
	orbs.ExchangeVectors();
	Check(orbs.NumAlphaOrbs == 1 && orbs.NumBetaOrbs == 2 && orbs.Vectors.size() == 3 &&
			  orbs.VectorsB.size() == 6 && orbs.Vectors[2] == 7.0f && orbs.VectorsB[5] == 5.0f,
		  "exchanging the vectors swaps the alpha and beta arrays");

	const float occ[3] = {2.0f, 1.0f, 0.5f};
	orbs.OrbOccupationB.assign(1, 9.0f);
	orbs.SetOccupancy(const_cast<float *>(occ), 3);
	Check(orbs.OrbOccupation.size() == 3 && orbs.OrbOccupation[2] == 0.5f && orbs.OrbOccupationB.empty() &&
			  orbs.TotalDensityPossible(),
		  "setting occupancies copies them and drops the beta set");

	orbs.setLabel("first label");
	orbs.setLabel("second");
	Check(std::strcmp(orbs.getLabel(), "second") == 0, "a label is replaced, not appended");
	orbs.setLabel(NULL);
	Check(std::strcmp(orbs.getLabel(), "") == 0, "a null label clears it");

	AODensity density;
	density.SetupMemory(4);
	Check(density.CheckDimension(4) && density.GetDensityArray() != NULL && density.GetDensityIndex() != NULL &&
			  density.GetDensityCheck() != NULL,
		  "an AO density sizes its arrays");
	density.GetDensityArray()[9] = 1.0f;	// the last of 4*5/2 elements
	AODensity copy = density;
	copy.GetDensityArray()[9] = 2.0f;
	Check(density.GetDensityArray()[9] == 1.0f && copy.GetDensityArray()[9] == 2.0f,
		  "a copied AO density is independent of the original");
}

/// True only if the bool's byte is 0; a stray 0xBE would pass `== false`
/// when the compiler tests just the low bit.
[[gnu::noinline]] static bool IsExactlyFalse(bool value) {
	unsigned char byte;
	memcpy(&byte, &value, 1);
	return byte == 0;
}

/// Constructors must set every member. The storage is filled with a pattern
/// that is neither zero nor a valid bool, so a member left alone shows up.
static void CheckDefaultConstructedMembers() {
	alignas(WinPrefs) unsigned char prefsStorage[sizeof(WinPrefs)];
	memset(prefsStorage, 0xBE, sizeof(prefsStorage));
	WinPrefs * prefs = new (prefsStorage) WinPrefs;
	Check(IsExactlyFalse(prefs->InvertGradient()) && IsExactlyFalse(prefs->DisplayGradient()),
		  "default WinPrefs does not invert or show the gradient");
	Check(prefs->GetAutoBond() == 0 && prefs->GetHHBondFlag() == 0 &&
		  prefs->GetRotateMode() == 0 && prefs->GetAnimateMode() == 0 &&
		  prefs->ChangeFileType() == 0,
		  "default WinPrefs flags are off");
	Check(prefs->GetStereoOffset() == 0 && prefs->GetLabelSize() == 0 &&
		  prefs->GetVectorScale() == 0.0f && prefs->GetQD3DFillBrightness() == 0.0f &&
		  prefs->GetQD3DPointBrightness() == 0.0f,
		  "default WinPrefs numbers are set");
	prefs->~WinPrefs();

	alignas(mpAtom) unsigned char atomStorage[sizeof(mpAtom)];
	memset(atomStorage, 0xBE, sizeof(atomStorage));
	mpAtom * atom = new (atomStorage) mpAtom;
	Check(atom->GetFragmentNumber() == 0, "default mpAtom is in no fragment");
	mpAtom copy(*atom);
	Check(copy.GetFragmentNumber() == 0, "a copy of a default mpAtom is in no fragment");
}

/// The first frame of a new molecule has no atoms or bonds to copy when its
/// memory is set up; memcpy must not be handed the null arrays (UBSan reports
/// it, the copy is of zero bytes).
static void CheckFrameMemorySetup() {
	MoleculeData data(NULL);
	Check(data.SetupFrameMemory(5, 4), "frame memory is set up for an empty first frame");
	Frame * frame = data.GetCurrentFramePtr();
	for (int i = 0; frame && i < 5; i++) frame->AddAtom(1, CPoint3D());
	Check(frame && frame->GetNumAtoms() == 5, "empty first frame takes the atoms it was set up for");
}

/// Reads `text` as a GAMESS log through a temporary file.
static bool ReadGAMESSLogText(const std::string & text, MoleculeData & data) {
	const std::string path = "core_reader_test_fragment.log";
	{
		std::ofstream out(path, std::ios::binary);
		out << text;
	}
	bool ok = false;
	try {
		ok = Read(path, data);
	} catch (const DataError &) {
	} catch (const FileError &) {
	}
	std::remove(path.c_str());
	return ok;
}

/// QM/MM (SIMOMM) logs. The fixtures are SYNTHETIC: exam01.log with the
/// sections the parser looks for inserted in the layout the parsing code
/// expects ("Cartesian Coordinates of Atoms in Bulk Model" with three lines
/// before the atoms and a dashed line after them; "QM+MM Energy (Hartree):"
/// followed by the value). They are not from a real GAMESS run.
/// extraBulkAtoms adds that many atoms to the bulk model list printed after the first
/// step, so that it is longer than the atom list of the frame it updates.
static void CheckQMMMLog(const std::string & src, const std::string & dashes, int extraBulkAtoms = 0) {
	std::ifstream in(src + "/tests/golden/inputs/gamess/exam01.log", std::ios::binary);
	std::string log((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
	const std::string tinker =
		" Cartesian Coordinates of Atoms in Bulk Model\n"
		"\n"
		"   Atom  Name        X           Y           Z\n"
		"     1   O       5.000000    6.000000    7.000000\n"
		"     2   H       5.500000    6.500000    7.500000\n" + dashes + "\n";
	size_t at = log.find(" ATOM      ATOMIC                      COORDINATES (BOHR)");
	// The energy of a step is printed after that step's orbitals, before the next search point.
	size_t firstFinal = log.find(" BEGINNING GEOMETRY SEARCH POINT NSERCH=   1");
	size_t secondFinal = log.find(" BEGINNING GEOMETRY SEARCH POINT NSERCH=   2");
	if (at == std::string::npos || firstFinal == std::string::npos || secondFinal == std::string::npos) {
		Check(false, "exam01.log has the places for the QM/MM fixture");
		return;
	}
	std::string longTinker = tinker;
	const std::string extra = "     3   H       1.000000    1.000000    1.000000\n";
	for (int i = 0; i < extraBulkAtoms; i++)
		longTinker.insert(longTinker.find(dashes), extra);
	log.insert(secondFinal, " QM+MM Energy (Hartree):  -99.25\n" + longTinker);
	log.insert(firstFinal, " QM+MM Energy (Hartree):  -99.5\n" + longTinker);
	log.insert(at, " QMMM PROCEDURE IS ON\n" + tinker + "\n");

	MoleculeData plain(NULL);
	MoleculeData data(NULL);
	if (!Read(src + "/tests/golden/inputs/gamess/exam01.log", plain) || !ReadGAMESSLogText(log, data)) {
		Check(false, "QM/MM fixture reads");
		return;
	}
	plain.SetCurrentFrame(1);
	const long baseAtoms = plain.GetCurrentFramePtr()->GetNumAtoms();
	data.SetCurrentFrame(1);
	Frame * frame = data.GetCurrentFramePtr();
	Check(frame->GetNumAtoms() == baseAtoms + 2, "QM/MM log has the bulk model atoms and the ab initio atoms");
	if (frame->GetNumAtoms() >= 2) {
		Check(SceneBuilderTestAccess::IsMMAtom(*frame, 0) && SceneBuilderTestAccess::IsMMAtom(*frame, 1) &&
			  !SceneBuilderTestAccess::IsMMAtom(*frame, 2), "bulk model atoms are marked as MM atoms");
		CPoint3D p;
		Check(frame->GetAtomPosition(1, p) && fabs(p.x - 5.5) < 1e-5 && fabs(p.z - 7.5) < 1e-5,
			  "bulk model coordinates are read");
	}
	Check(fabs(frame->GetEnergy() - (-99.5)) < 1e-9, "QM+MM energy of the first frame is read");
	data.SetCurrentFrame(2);
	Check(fabs(data.GetCurrentFramePtr()->GetEnergy() - (-99.25)) < 1e-9, "QM+MM energy of the second frame is read");
}

static void CheckFile(const std::string & dir, const char * file, long frames, long atoms,
					  double energy = 0.0) {
	MoleculeData data(NULL);
	std::string name(file);
	if (!Read(dir + "/" + file, data)) {
		Check(false, name + " reads");
		return;
	}
	Check(data.GetNumFrames() == frames, name + " frames == " + std::to_string(frames));
	data.SetCurrentFrame(1);
	Check(data.GetCurrentFramePtr()->GetNumAtoms() == atoms, name + " atoms == " + std::to_string(atoms));
	if (energy != 0.0)
		Check(fabs(data.GetCurrentFramePtr()->GetEnergy() - energy) < 1e-9,
			  name + " energy == " + std::to_string(energy));
}

/// The powers of x, y and z of a Cartesian function.
struct Powers {
	int x, y, z;
};

/// The s, p, d, f and g functions in the order the Molden format defines.
static const std::vector<Powers> & MolDenShell(int l) {
	static const std::vector<Powers> kShells[5] = {
		{{0, 0, 0}},
		{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
		{{2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}},
		{{3, 0, 0},
		 {0, 3, 0},
		 {0, 0, 3},
		 {1, 2, 0},
		 {2, 1, 0},
		 {2, 0, 1},
		 {1, 0, 2},
		 {0, 1, 2},
		 {0, 2, 1},
		 {1, 1, 1}},
		{{4, 0, 0},
		 {0, 4, 0},
		 {0, 0, 4},
		 {3, 1, 0},
		 {3, 0, 1},
		 {1, 3, 0},
		 {0, 3, 1},
		 {1, 0, 3},
		 {0, 1, 3},
		 {2, 2, 0},
		 {2, 0, 2},
		 {0, 2, 2},
		 {2, 1, 1},
		 {1, 2, 1},
		 {1, 1, 2}}};
	return kShells[l];
}

/// The individually normalized primitive Gaussian x^i y^j z^k exp(-a r^2).
static double CartesianGaussian(const Powers & p, double a, double x, double y, double z) {
	auto oddFactorial = [](int n) {
		double result = 1.0;
		for (int k = 2 * n - 1; k > 1; k -= 2) result *= k;
		return result;
	};
	const double norm = std::pow(2.0 * a / std::acos(-1.0), 0.75) *
						std::sqrt(std::pow(4.0 * a, p.x + p.y + p.z) /
								  (oddFactorial(p.x) * oddFactorial(p.y) * oddFactorial(p.z)));
	return norm * std::pow(x, p.x) * std::pow(y, p.y) * std::pow(z, p.z) *
		   std::exp(-a * (x * x + y * y + z * z));
}

/// The coefficients of a Molden file come in the Molden order of the Cartesian functions and are
/// stored in the internal one, which differs for f shells.
static void CheckMolDenFunctionOrder() {
	// Where each Molden f function (in Molden order) goes in the internal order.
	const long kInternalF[10] = {0, 1, 2, 5, 3, 4, 7, 8, 6, 9};
	const double exponent = 0.8;
	// Two atoms, so that the second f shell does not start where the first one does.
	const std::vector<std::vector<int>> atomShells = {{0, 1, 2, 3, 4}, {0, 3}};
	std::string gto = "[GTO]\n";
	std::vector<long> internal; // the internal position of each function of the file
	for (size_t atom = 0; atom < atomShells.size(); atom++) {
		gto += std::to_string(atom + 1) + " 0\n";
		for (int l : atomShells[atom]) {
			gto += std::string(1, "spdfg"[l]) + " 1 1.00\n 0.8 1.0\n";
			const long start = static_cast<long>(internal.size());
			for (long f = 0; f < static_cast<long>(MolDenShell(l).size()); f++)
				internal.push_back(start + (l == 3 ? kInternalF[f] : f));
		}
		gto += "\n";
	}
	const long nBasis = static_cast<long>(internal.size());

	std::string mo = "[MO]\n";
	auto orbital = [&](const char * spin, const std::vector<float> & coefficients) {
		mo += std::string(" Sym= A\n Ene= -1.0\n Spin= ") + spin + "\n Occup= 1.0\n";
		for (long i = 0; i < nBasis; i++)
			mo += std::to_string(i + 1) + " " + std::to_string(coefficients[i]) + "\n";
	};
	std::vector<float> alpha(nBasis), beta(nBasis);
	for (long i = 0; i < nBasis; i++) {
		alpha[i] = static_cast<float>(i + 1);
		beta[i] = -static_cast<float>(i + 1);
	}
	orbital("Alpha", alpha);
	orbital("Beta", beta);
	// Then one orbital for each d, f and g function of the first atom (functions 4 to 34).
	const long firstUnit = 4, units = 31;
	for (long i = 0; i < units; i++) {
		std::vector<float> unit(nBasis, 0.0f);
		unit[firstUnit + i] = 1.0f;
		orbital("Alpha", unit);
	}

	const std::string path = "core_reader_test_order.molden";
	std::ofstream(path, std::ios::binary)
		<< "[Molden Format]\n[Atoms] Angs\nO 1 8 0.0 0.0 0.0\nH 2 1 0.0 0.0 1.0\n"
		<< gto << mo;
	MoleculeData data(NULL);
	const bool read = Read(path, data);
	std::remove(path.c_str());
	const Frame * frame = read ? data.GetCurrentFramePtr() : nullptr;
	if (!frame || frame->GetOrbitalSetVector().empty() || !data.GetBasisSet()) {
		Check(false, "Molden s to g orbitals read");
		return;
	}
	const OrbitalRec & orbs = *frame->GetOrbitalSetVector()[0];
	Check(orbs.NumBasisFunctions == nBasis && orbs.NumAlphaOrbs == units + 1 &&
			  orbs.NumBetaOrbs == 1,
		  "Molden s to g orbitals read");
	if (orbs.NumBasisFunctions != nBasis || orbs.NumAlphaOrbs != units + 1 || orbs.NumBetaOrbs != 1)
		return;

	bool alphaOrdered = true, betaOrdered = true;
	for (long i = 0; i < nBasis; i++) {
		alphaOrdered = alphaOrdered && orbs.Vectors[internal[i]] == alpha[i];
		betaOrdered = betaOrdered && orbs.VectorsB[internal[i]] == beta[i];
	}
	Check(alphaOrdered, "Molden alpha coefficients are stored in the internal function order");
	Check(betaOrdered, "Molden beta coefficients are stored in the internal function order");

	// Each unit orbital is its Molden function, at points off every axis and plane (Bohr).
	const float points[][3] = {{0.3f, -0.5f, 0.7f}, {-0.9f, 0.4f, 0.2f}, {0.6f, 0.8f, -0.4f}};
	long unit = 1;
	for (int l = 2; l <= 4; l++) {
		for (const Powers & p : MolDenShell(l)) {
			bool same = true;
			for (const float * r : points) {
				const float value = CalculateMOAmplitude(
					r[0], r[1], r[2], frame->GetAtomData(), data.GetBasisSet(),
					orbs.Vectors.data() + unit * nBasis, frame->GetNumAtoms(), false);
				same = same &&
					   std::fabs(value - CartesianGaussian(p, exponent, r[0], r[1], r[2])) < 1.0e-5;
			}
			Check(same, "Molden function x" + std::to_string(p.x) + " y" + std::to_string(p.y) +
							" z" + std::to_string(p.z) + " has its value");
			unit++;
		}
	}
}

/// The normalized real spherical function r^l S_lm exp(-a r^2), without the Condon-Shortley phase:
/// cos(m phi) for m >= 0, sin(|m| phi) for m < 0.
static double SphericalGaussian(int l, int m, double a, double x, double y, double z) {
	const double pi = std::acos(-1.0);
	const int order = std::abs(m);
	const double r = std::sqrt(x * x + y * y + z * z), c = z / r, s = std::sqrt(1.0 - c * c);
	double previous = 0.0, legendre = 1.0; // P_order^order, then up in l
	for (int k = 1; k <= order; k++) legendre *= (2 * k - 1) * s;
	for (int k = order + 1; k <= l; k++) {
		const double next = ((2 * k - 1) * c * legendre - (k + order - 1) * previous) / (k - order);
		previous = legendre;
		legendre = next;
	}
	double angularNorm = (2 * l + 1) / (4.0 * pi) * (order ? 2.0 : 1.0);
	for (int k = l - order + 1; k <= l + order; k++) angularNorm /= k;
	const double radialNorm = 2.0 * std::pow(2.0 * a, l + 1.5) / std::tgamma(l + 1.5);
	const double phi = std::atan2(y, x);
	return std::sqrt(angularNorm * radialNorm) * legendre *
		   (m >= 0 ? std::cos(order * phi) : std::sin(order * phi)) * std::pow(r, l) *
		   std::exp(-a * r * r);
}

/// Reads a Molden file with one shell of each angular momentum d to i on one atom, and one orbital
/// for each of its functions.
static bool ReadMolDenUnits(const std::string & title, const std::string & sections,
							const std::string & gtoLines, const std::vector<int> & counts,
							MoleculeData & data) {
	std::string text =
		"[Molden Format]\n[Title]\n " + title + "\n[Atoms] AU\nO 1 8 0.0 0.0 0.0\n[GTO]\n1 0\n";
	int total = 0;
	for (size_t shell = 0; shell < counts.size(); shell++) {
		text += std::string(1, "dfghi"[shell]) + gtoLines;
		total += counts[shell];
	}
	text += "\n" + sections + "[MO]\n";
	for (int unit = 0; unit < total; unit++) {
		text += " Sym= A\n Ene= -1.0\n Spin= Alpha\n Occup= 2.0\n";
		for (int i = 0; i < total; i++)
			text += std::to_string(i + 1) + (i == unit ? " 1.0\n" : " 0.0\n");
	}
	const std::string path = "core_reader_test_spherical.molden";
	std::ofstream(path, std::ios::binary) << text;
	const bool read = Read(path, data);
	std::remove(path.c_str());
	return read && data.GetBasisSet() &&
		   !data.GetCurrentFramePtr()->GetOrbitalSetVector().empty() &&
		   data.GetCurrentFramePtr()->GetOrbitalSetVector()[0]->NumAlphaOrbs == total;
}

/// Orbitals over spherical harmonic functions are the functions the Molden format defines, for each
/// section that asks for them, wherever the shells are Cartesian as well.
static void CheckMolDenSphericalOrbitals() {
	const double a = 0.8;
	const float points[][3] = {{0.3f, -0.5f, 0.7f}, {-0.9f, 0.4f, 0.2f}, {0.6f, 0.8f, -0.4f}};
	// The values of the unit orbitals of shells d, f, ... with the given numbers of functions.
	auto check = [&](const std::string & name, const std::string & title,
					 const std::string & sections, const std::string & gto,
					 const std::vector<int> & counts, bool orca) {
		MoleculeData data(NULL);
		if (!ReadMolDenUnits(title, sections, gto, counts, data)) {
			Check(false, name + ": orbitals read");
			return;
		}
		const Frame & frame = *data.GetCurrentFramePtr();
		const OrbitalRec & orbs = *frame.GetOrbitalSetVector()[0];
		long unit = 0;
		for (size_t shell = 0; shell < counts.size(); shell++) {
			const int l = static_cast<int>(shell) + 2;
			const bool spherical = counts[shell] == 2 * l + 1;
			for (int f = 0; f < counts[shell]; f++, unit++) {
				const int m = (f % 2) ? (f + 1) / 2 : -f / 2; // 0, +1, -1, +2, -2, ...
				const double sign = (orca && (std::abs(m) == 3 || std::abs(m) == 4)) ? -1.0 : 1.0;
				bool same = true;
				for (const float * r : points) {
					const double expected =
						spherical ? sign * SphericalGaussian(l, m, a, r[0], r[1], r[2])
								  : CartesianGaussian(MolDenShell(l)[f], a, r[0], r[1], r[2]);
					const float value = CalculateMOAmplitude(
						r[0], r[1], r[2], frame.GetAtomData(), data.GetBasisSet(),
						orbs.Vectors.data() + unit * orbs.NumBasisFunctions, 1, false);
					same = same && std::fabs(value - expected) < 1.0e-5;
				}
				Check(same, name + ": function " + std::to_string(f + 1) +
								" of shell l = " + std::to_string(l) + " has its value");
			}
		}
	};
	const std::string one = " 1 1.00\n 0.8 1.0\n";
	check("Molden [5D] [9G]", "test", "[5D]\n[9G]\n", one, {5, 7, 9, 11, 13}, false);
	check("Molden [5d7f]", "test", "[5d7f]\n", one, {5, 7, 15}, false);
	check("Molden [5D10F]", "test", "[5D10F]\n", one, {5, 10}, false);
	check("Molden [7F]", "test", "[7F]\n", one, {6, 7}, false);
	// Two equal primitives with coefficients that add up to 2, not 1
	check("Molden, contractions not normalized", "test", "[5D]\n", " 2 1.00\n 0.8 1.5\n 0.8 0.5\n",
		  {5, 7}, false);
	check("Molden from ORCA", "Molden file created by orca_2mkl for BaseName=x",
		  "[5D]\n[7F]\n[9G]\n", one, {5, 7, 9, 11}, true);

	// ORCA's coefficients include the normalization of the primitives, exponent^((2l+3)/4) for each.
	MoleculeData orca(NULL), plain(NULL);
	const double low = 0.8, high = 3.0, power = 7.0 / 4.0; // a d shell
	auto shell = [&](double c1, double c2) {
		return " 2 1.00\n 0.8 " + std::to_string(c1) + "\n 3.0 " + std::to_string(c2) + "\n";
	};
	const bool read =
		ReadMolDenUnits("created by orca_2mkl", "[5D]\n",
						shell(0.6 * std::pow(low, power), 0.5 * std::pow(high, power)), {5},
						orca) &&
		ReadMolDenUnits("test", "[5D]\n", shell(0.6, 0.5), {5}, plain);
	Check(read, "Molden from ORCA: contracted shell read");
	if (!read) return;
	const std::vector<float> & fromORCA = orca.GetBasisSet()->Shells[0].NormCoef;
	const std::vector<float> & fromOther = plain.GetBasisSet()->Shells[0].NormCoef;
	Check(std::fabs(fromORCA[0] - fromOther[0]) < 1.0e-4 &&
			  std::fabs(fromORCA[1] - fromOther[1]) < 1.0e-4,
		  "Molden from ORCA: the normalization of the primitives is taken out");
}

/// Orbital labels longer than GAMESS's four characters survive a Molden read and a CML round trip;
/// longer ones than kMaxSymLabelLength are cut.
static void CheckLongOrbitalLabels() {
	const std::string exact(kMaxSymLabelLength, 'e');
	const std::vector<std::string> written = {"O1-H2_sigma", "a<b&c>d", exact,
											  std::string(60, 'x')};
	const std::vector<std::string> expected = {"O1-H2_sigma", "a<b&c>d", exact,
											   std::string(kMaxSymLabelLength, 'x')};
	// An s and a p shell hold four orbitals, alpha and beta each.
	std::string text = "[Molden Format]\n[Atoms] Angs\nH 1 1 0.0 0.0 0.0\n[GTO]\n1 0\n s 1 1.00\n "
					   "0.8 1.0\n p 1 1.00\n"
					   " 0.8 1.0\n\n[MO]\n";
	for (const char * spin : {"Alpha", "Beta"})
		for (const std::string & label : written)
			text += " Sym= " + label + "\n Ene= -1.0\n Spin= " + spin +
					"\n Occup= 1.0\n1 1.0\n2 0.0\n3 0.0\n4 0.0\n";
	const std::string path = "core_reader_test_labels.molden";
	std::ofstream(path, std::ios::binary) << text;
	MoleculeData data(NULL);
	const bool read = Read(path, data);
	std::remove(path.c_str());

	auto labelled = [&](MoleculeData & molecule) {
		const Frame * frame = molecule.GetCurrentFramePtr();
		if (!frame || frame->GetOrbitalSetVector().empty()) return false;
		const OrbitalRec & orbs = *frame->GetOrbitalSetVector()[0];
		return orbs.SymType == expected && orbs.SymTypeB == expected;
	};
	Check(read && labelled(data), "long Molden orbital labels are read and cut at the limit");

	static long messages = 0;
	messages = 0;
	SetMessageSink([](MessageLevel, const char *) { messages++; });
	const std::string type =
		labelled(data) ? data.GetCurrentFramePtr()->GetOrbitalSetVector()[0]->getOrbitalTypeText()
					   : "";
	SetMessageSink(nullptr);
	Check(type == "Molecular Orbitals" && messages == 0,
		  "Molden orbitals have a name without a message");
	MoleculeData copy(NULL);
	const bool back = read && CMLRoundTrip(data, copy);
	if (back) copy.SetCurrentFrame(1);
	Check(back && labelled(copy), "long orbital labels come back from CML");
}

int main(int argc, char ** argv) {
	if (argc != 3) {
		fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory>\n", argv[0]);
		return 2;
	}
	Check(LoadTestPreferences(argv[1]), "default preferences read");
	CheckLineBackups();
	CheckLastLineWithoutNewline();
	CheckLineEndingsAcrossBufferBoundary();
	CheckEmptyFileBufferThrows();
	CheckOrbitalResize();
	CheckOrbitalOwnership();
	CheckMolDenFunctionOrder();
	CheckMolDenSphericalOrbitals();
	CheckLongOrbitalLabels();
	CheckFrameMemorySetup();
	CheckDefaultConstructedMembers();
	std::string src(argv[2]);
	// Cut inside the orbital vectors (CI and EOM-CC natural orbitals: exam32,
	// 34, 45) the readers must give up on the orbitals, not dereference them.
	for (const char * name : {"exam01.log", "exam32.log", "exam34.log", "exam45.log"})
		for (int percent : {3, 10, 33, 50, 77, 95})
			CheckTruncatedRead(src + "/tests/golden/inputs/gamess/" + name, percent);
	CheckQMMMLog(src, "  -----------------------------");
	CheckQMMMLog(src, "-----------------------------");
	CheckQMMMLog(src, "-----------------------------", 6);
	CheckFile(src, "samples/water.log", 1, 3, -74.9659012171);
	CheckFile(src, "tests/golden/inputs/water_rhf.inp", 1, 3);
	CheckFile(src, "tests/golden/inputs/ethanol_2frames.xyz", 2, 9);
	CheckFile(src, "tests/golden/inputs/ethanol.pdb", 1, 9);
	CheckFile(src, "tests/golden/inputs/ethanol.mol", 1, 9);

	MoleculeData sceneData(NULL);
	if (!Read(src + "/tests/golden/inputs/ethanol.pdb", sceneData)) {
		Check(false, "scene input reads");
	} else {
		sceneData.SetCurrentFrame(1);
		Scene scene = SceneBuilder::Build(sceneData, *gPreferences);
		Scene molecularGeometry =
			SceneBuilder::BuildMolecularGeometry(sceneData, *gPreferences);
		Check(scene.atoms.size() == 9, "scene atoms == 9");
		Check(scene.bonds.size() >= 8, "scene bonds >= 8");
		Check(molecularGeometry.atoms.size() == scene.atoms.size() &&
			  molecularGeometry.bonds.size() == scene.bonds.size(),
			  "molecular geometry scene contains atoms and bonds");
		for (const SceneAtom & atom : scene.atoms) {
			Check(atom.visible && atom.drawnRadius >= 0.0f, "scene atom is drawable");
		}
		for (const SceneBond & bond : scene.bonds) {
			Check(bond.atom1 != bond.atom2 && bond.visible, "scene bond is drawable");
		}
		gPreferences->DrawWireFrame(true);
		Scene wireframe = SceneBuilder::Build(sceneData, *gPreferences);
		Check(wireframe.atomStyle == SceneAtomStyle::Wireframe,
			  "scene wireframe style");
		Check(wireframe.Dump().find("atom_style: wireframe") != std::string::npos,
			  "scene dump wireframe style");
		gPreferences->DrawWireFrame(false);
	}

	MoleculeData gradientData(NULL);
	if (!Read(src + "/tests/golden/inputs/gamess/exam02.log", gradientData)) {
		Check(false, "gradient scene input reads");
	} else {
		gradientData.SetCurrentFrame(1);
		Frame * frame = gradientData.GetCurrentFramePtr();
		if (!frame || frame->GetNumAtoms() == 0) {
			Check(false, "gradient scene has atoms");
		} else {
			SceneBuilderTestAccess::HideAtom(*frame, 0);
			gPreferences->DisplayGradient(true);
			Scene gradientScene = SceneBuilder::Build(gradientData, *gPreferences);
			bool hasGradient = false;
			bool includesHiddenAtom = false;
			bool hasArrowWidth = false;
			for (const SceneVector & vector : gradientScene.vectors) {
				hasGradient = true;
				includesHiddenAtom = includesHiddenAtom || vector.atomIndex == 0;
				hasArrowWidth = hasArrowWidth || vector.width > 0.0f;
			}
			Check(hasGradient, "gradient vectors are included in the scene");
			Check(!includesHiddenAtom, "hidden atoms do not emit gradient vectors");
			Check(hasArrowWidth, "gradient vectors include render width");
			gPreferences->DisplayGradient(false);
		}
	}

	// Gradient summary values: read when the log prints them, otherwise derived
	// from the vectors, and never reported as a number when neither is possible.
	CheckGradientSummary(src + "/tests/golden/inputs/gamess/exam02.log", 1,
						 0.027589766, 0.057578167);	// as printed by GAMESS
	CheckGradientSummary(src + "/tests/golden/inputs/gamess/exam10.log", -1,
						 1.1909333e-7, 2.52e-7);	// derived: no summary lines in the log
	CheckGradientSummary(src + "/tests/golden/inputs/gamess/exam18.log", -1,
						 9.4686e-8, 1.64e-7);
	CheckGradientSummary(src + "/samples/water.log", -1,
						 1.1909333e-7, 2.52e-7);	// GAMESS 2006 table without a units line

	// Molden [GEOCONV] max-force is the maximum gradient and rms-force the RMS.
	{
		MoleculeData molden(NULL);
		if (!Read(src + "/tests/golden/inputs/molden/geoconv.molden", molden)) {
			Check(false, "Molden GEOCONV input reads");
		} else {
			molden.SetCurrentFrame(1);
			Frame * f1 = molden.GetCurrentFramePtr();
			molden.SetCurrentFrame(2);
			Frame * f2 = molden.GetCurrentFramePtr();
			Check(molden.GetNumFrames() == 2 && f1 && f2, "Molden GEOCONV input has two frames");
			if (f1 && f2) {
				Check(f1->HasMaxGradient() && f1->HasRMSGradient() && f2->HasMaxGradient() &&
					  f2->HasRMSGradient(), "Molden GEOCONV gradient summary is available");
				Check(std::fabs(f1->GetMaxGradient() - 0.03f) < 1e-6 &&
					  std::fabs(f2->GetMaxGradient() - 0.01f) < 1e-6,
					  "Molden max-force is the maximum gradient");
				Check(std::fabs(f1->GetRMSGradient() - 0.02f) < 1e-6 &&
					  std::fabs(f2->GetRMSGradient() - 0.005f) < 1e-6,
					  "Molden rms-force is the RMS gradient");
			}
		}
	}

	// The [GEOCONV] section repeats the energies, so cut it off to see that the
	// "scf done:" comments of [GEOMETRIES] are read on their own.
	{
		std::ifstream in(src + "/tests/golden/inputs/molden/geoconv.molden", std::ios::binary);
		std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
		content.resize(content.find("[GEOCONV]"));
		const std::string cut = "core_reader_test_geometries.molden";
		{
			std::ofstream out(cut, std::ios::binary);
			out << content;
		}
		MoleculeData molden(NULL);
		if (!Read(cut, molden)) {
			Check(false, "Molden [GEOMETRIES]-only input reads");
		} else {
			Check(molden.GetNumFrames() == 2, "Molden [GEOMETRIES]-only input has two frames");
			molden.SetCurrentFrame(1);
			double e1 = molden.GetCurrentFramePtr()->GetEnergy();
			molden.SetCurrentFrame(2);
			double e2 = molden.GetCurrentFramePtr()->GetEnergy();
			Check(std::fabs(e1 - (-75.9)) < 1e-9 && std::fabs(e2 - (-75.95)) < 1e-9,
				  "Molden [GEOMETRIES] energies are read from the 'scf done:' comments");
		}
		std::remove(cut.c_str());
	}

	CheckCMLGradientRoundTrip(src + "/tests/golden/inputs/gamess/exam02.log", 1);
	CheckCMLGradientRoundTrip(src + "/tests/golden/inputs/gamess/exam10.log", -1);

	MoleculeData vibrationData(NULL);
	if (!Read(src + "/tests/golden/inputs/gamess/exam10.log", vibrationData)) {
		Check(false, "vibration scene input reads");
	} else {
		vibrationData.SetCurrentFrame(1);
		vibrationData.SetDrawMode(true);
		Frame * frame = vibrationData.GetCurrentFramePtr();
		if (!frame || frame->GetNumAtoms() == 0) {
			Check(false, "vibration scene has atoms");
		} else {
			SceneBuilderTestAccess::HideAtom(*frame, 0);
			Scene vibrationScene = SceneBuilder::Build(vibrationData, *gPreferences);
			bool hasModeVector = false;
			bool includesHiddenAtom = false;
			for (const SceneVector & vector : vibrationScene.vectors) {
				if (vector.kind == SceneVectorKind::Gradient) continue;
				hasModeVector = true;
				includesHiddenAtom = includesHiddenAtom || vector.atomIndex == 0;
			}
			Check(hasModeVector, "normal-mode vectors are included in the scene");
			Check(!includesHiddenAtom, "hidden atoms do not emit normal-mode vectors");
		}
		vibrationData.SetDrawMode(false);
	}
	return gFailures ? 1 : 0;
}
