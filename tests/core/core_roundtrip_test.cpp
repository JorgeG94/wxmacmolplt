/*
 * CML round trip: every golden input is read, written as CML with its
 * preferences, read back with readPrefs=true and compared with the original;
 * writing the copy again must give the same bytes. Core library only.
 *
 * What CML does not carry, and so is not compared: surfaces, annotations,
 * the FMO/EFP fragment tables and the window layout. Orbital vectors, basis
 * sets and the GAMESS input groups are carried; the input groups are covered
 * by the byte comparison of the second write.
 *
 * Usage: core_roundtrip_test <MacMolPlt.Prefs.xml> <source directory> [--strict]
 *
 * Checks are grouped. A group listed in kKnownBroken is a defect that has
 * not been fixed yet: its failures print as XFAIL and do not fail the test,
 * but a listed group that passes fails the test, so the entry gets removed
 * with the fix. --strict ignores the list, to see the failures.
 */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Prefs.h"
#include "Progress.h"
#include "BFiles.h"
#include "FileReader.h"
#include "BasisSet.h"
#include "Gradient.h"
#include "InputData.h"
#include "TestPrefs.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

/// Reaches the private data the comparison needs (the classes befriend it).
class CoreAccess {
public:
	static const char * Description(const MoleculeData & data) {return data.GetDescription();}
	static const VibRec * Vibs(const Frame & frame) { return frame.Vibs.get(); }
	static VibRec * MutableVibs(Frame & frame) { return frame.Vibs.get(); }
	static GradientData * Gradient(Frame & frame) {return frame.Gradient.get();}
	static const std::vector<EnergyValue> & Energies(const Frame & frame) {return frame.Energies;}
	// GetInputData() creates the options when there are none, which the write would then carry.
	static InputData * InputOptions(MoleculeData & data) {return data.InputOptions.get();}
	static long IRCPoint(const Frame & frame) {return frame.IRCPt;}
};

namespace {

/// Defects that are known and not yet fixed; each entry goes with its fix.
const std::set<std::string> kKnownBroken = {};

struct GroupResult {
	int checks = 0;
	int failures = 0;
	std::string firstFailure;
};

std::map<std::string, GroupResult> gGroups;
bool gStrict = false;

void Check(const std::string & group, bool ok, const std::string & what) {
	GroupResult & g = gGroups[group];
	g.checks++;
	if (!ok) {
		g.failures++;
		if (g.firstFailure.empty()) g.firstFailure = what;
	}
}

/// Relative comparison for values CML prints with 6 significant digits.
bool Near(double a, double b, double relative = 1e-5, double absolute = 1e-12) {
	return std::fabs(a - b) <= relative * std::max(std::fabs(a), std::fabs(b)) + absolute;
}

bool NearVectors(const std::vector<float> & a, const std::vector<float> & b) {
	if (a.size() != b.size()) return false;
	for (size_t i = 0; i < a.size(); i++)
		if (!Near(a[i], b[i])) return false;
	return true;
}

bool NearArrays(const float * a, const float * b, long n) {
	if ((a == nullptr) != (b == nullptr)) return false;
	for (long i = 0; a && i < n; i++)
		if (!Near(a[i], b[i])) return false;
	return true;
}

/// Symmetry labels are compared without trailing spaces.
std::string SymLabel(std::string label) {
	while (!label.empty() && label.back() == ' ') label.pop_back();
	return label;
}

bool SameSymmetry(const std::vector<std::string> & a, const std::vector<std::string> & b, long n) {
	if (a.empty() != b.empty()) return false;
	for (long i = 0; !a.empty() && i < n; i++)
		if (SymLabel(a[i]) != SymLabel(b[i])) return false;
	return true;
}

/// Orbital arrays are std::vectors; an empty one is "absent" for the comparison.
bool NearArrays(const std::vector<float> & a, const std::vector<float> & b, long n) {
	return NearArrays(a.empty() ? nullptr : a.data(), b.empty() ? nullptr : b.data(), n);
}

std::string Describe(const std::string & input, long frame) {
	return input + " frame " + std::to_string(frame);
}

bool ReadInput(const std::string & path, MoleculeData & data) {
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	return reader.ReadFile(path) > 0;
}

/// Writes data as CML (all frames, with preferences) and returns the text.
std::string WriteCML(MoleculeData & data) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(tmpfile(), fclose);
	if (!file) return std::string();
	{
		BufferFile buffer(file.get(), true);
		data.WriteCMLFile(&buffer, gPreferences, NULL, true, true);
	}
	fflush(file.get());
	long size = ftell(file.get());
	if (size <= 0) return std::string();
	rewind(file.get());
	std::string text(static_cast<size_t>(size), '\0');
	if (fread(&text[0], 1, text.size(), file.get()) != text.size()) return std::string();
	return text;
}

bool ReadCML(const std::string & text, MoleculeData & data, bool readPrefs) {
	std::string bytes(text);	// BufferFile takes a mutable buffer
	BufferFile buffer(bytes.data(), static_cast<long>(bytes.size()));
	Progress progress;
	return data.OpenCMLFile(&buffer, gPreferences, NULL, &progress, readPrefs) > 0;
}

void CompareGeometry(const std::string & name, long index, Frame & a, Frame & b) {
	const std::string where = Describe(name, index);
	Check("frames", a.GetNumAtoms() == b.GetNumAtoms(), where + ": atom count");
	if (a.GetNumAtoms() != b.GetNumAtoms()) return;
	for (long i = 0; i < a.GetNumAtoms(); i++) {
		CPoint3D pa, pb;
		a.GetAtomPosition(i, pa);
		b.GetAtomPosition(i, pb);
		// Coordinates are written with 6 decimals.
		Check("frames", a.GetAtomType(i) == b.GetAtomType(i), where + ": atom type " + std::to_string(i));
		Check("frames", Near(pa.x, pb.x, 1e-5, 1e-6) && Near(pa.y, pb.y, 1e-5, 1e-6) &&
				Near(pa.z, pb.z, 1e-5, 1e-6), where + ": atom position " + std::to_string(i));
	}
	Check("bonds", a.GetNumBonds() == b.GetNumBonds(), where + ": bond count");
	if (a.GetNumBonds() != b.GetNumBonds()) return;
	for (long i = 0; i < a.GetNumBonds(); i++) {
		Check("bonds", a.GetBondAtom(i, 0) == b.GetBondAtom(i, 0) &&
				a.GetBondAtom(i, 1) == b.GetBondAtom(i, 1) &&
				a.GetBondOrder(i) == b.GetBondOrder(i), where + ": bond " + std::to_string(i));
	}
}

void CompareEnergies(const std::string & name, long index, const Frame & a, const Frame & b) {
	const std::string where = Describe(name, index);
	Check("energies", Near(a.GetEnergy(), b.GetEnergy(), 1e-9), where + ": energy");
	const std::vector<EnergyValue> & ea = CoreAccess::Energies(a);
	const std::vector<EnergyValue> & eb = CoreAccess::Energies(b);
	bool same = ea.size() == eb.size();
	for (size_t i = 0; same && i < ea.size(); i++)
		same = ea[i].type == eb[i].type && Near(ea[i].value, eb[i].value, 1e-9);
	Check("energies", same, where + ": energy list");
	Check("energies", Near(a.GetTime(), b.GetTime()), where + ": time");
	Check("energies", CoreAccess::IRCPoint(a) == CoreAccess::IRCPoint(b), where + ": IRC point");
}

/// Gradients are floats: they must come back bit for bit.
void CompareGradients(const std::string & name, long index, Frame & a, Frame & b) {
	const std::string where = Describe(name, index);
	Check("gradient-summary", a.HasRMSGradient() == b.HasRMSGradient() &&
			a.HasMaxGradient() == b.HasMaxGradient(), where + ": gradient summary known");
	if (a.HasRMSGradient() && b.HasRMSGradient())
		Check("gradient-summary", a.GetRMSGradient() == b.GetRMSGradient(), where + ": RMS gradient");
	if (a.HasMaxGradient() && b.HasMaxGradient())
		Check("gradient-summary", a.GetMaxGradient() == b.GetMaxGradient(), where + ": maximum gradient");
	const bool vectors = a.GradientVectorAvailable();
	Check("gradient", vectors == b.GradientVectorAvailable(), where + ": gradient vectors present");
	if (!vectors || !b.GradientVectorAvailable()) return;
	bool same = true;
	for (long i = 0; i < a.GetNumAtoms(); i++) {
		CPoint3D ga, gb;
		a.RetrieveAtomGradient(i, ga);
		b.RetrieveAtomGradient(i, gb);
		same = same && ga.x == gb.x && ga.y == gb.y && ga.z == gb.z;
	}
	Check("gradient", same, where + ": gradient vectors");
}

void CompareVibrations(const std::string & name, long index, const Frame & fa, const Frame & fb) {
	const std::string where = Describe(name, index);
	const VibRec * a = CoreAccess::Vibs(fa);
	const VibRec * b = CoreAccess::Vibs(fb);
	Check("vib-modes", (a == nullptr) == (b == nullptr), where + ": vibrations present");
	if (!a || !b) return;
	Check("vib-modes", a->NumModes == b->NumModes, where + ": number of modes");
	Check("vib-frequencies", a->Frequencies == b->Frequencies, where + ": frequencies");
	Check("vib-symmetry", a->Symmetry == b->Symmetry, where + ": symmetry labels");
	Check("vib-intensities", NearVectors(a->Intensities, b->Intensities), where + ": IR intensities");
	Check("vib-intensities", NearVectors(a->ReducedMass, b->ReducedMass), where + ": reduced masses");
	Check("vib-intensities", NearVectors(a->RamanIntensity, b->RamanIntensity), where + ": Raman intensities");
	Check("vib-intensities", NearVectors(a->Depolarization, b->Depolarization), where + ": depolarization");
	bool modes = a->NormMode.size() == b->NormMode.size();
	for (size_t i = 0; modes && i < a->NormMode.size(); i++)
		modes = Near(a->NormMode[i].x, b->NormMode[i].x) && Near(a->NormMode[i].y, b->NormMode[i].y) &&
				Near(a->NormMode[i].z, b->NormMode[i].z);
	Check("vib-modes", modes, where + ": normal modes");
}

void CompareOrbitals(const std::string & name, long index, const Frame & a, const Frame & b) {
	const std::string where = Describe(name, index);
	const auto & oa = a.GetOrbitalSetVector();
	const auto & ob = b.GetOrbitalSetVector();
	Check("orbitals", oa.size() == ob.size(), where + ": orbital set count");
	if (oa.size() != ob.size()) return;
	for (size_t s = 0; s < oa.size(); s++) {
		const OrbitalRec * x = oa[s].get();
		const OrbitalRec * y = ob[s].get();
		const std::string set = where + " orbital set " + std::to_string(s);
		Check("orbitals", x->NumAlphaOrbs == y->NumAlphaOrbs && x->NumBetaOrbs == y->NumBetaOrbs &&
				x->NumOccupiedAlphaOrbs == y->NumOccupiedAlphaOrbs &&
				x->NumOccupiedBetaOrbs == y->NumOccupiedBetaOrbs &&
				x->NumBasisFunctions == y->NumBasisFunctions &&
				x->StartingOffset == y->StartingOffset, set + ": counts");
		Check("orbitals", x->BaseWavefunction == y->BaseWavefunction &&
				x->OrbitalType == y->OrbitalType, set + ": kind");
		Check("orbitals", x->Label == y->Label,
			  set + ": label");
		if (x->NumAlphaOrbs != y->NumAlphaOrbs || x->NumBetaOrbs != y->NumBetaOrbs ||
				x->NumBasisFunctions != y->NumBasisFunctions) continue;
		Check("orbitals", NearArrays(x->Energy, y->Energy, x->NumAlphaOrbs) &&
				NearArrays(x->EnergyB, y->EnergyB, x->NumBetaOrbs), set + ": energies");
		Check("orbitals", NearArrays(x->OrbOccupation, y->OrbOccupation, x->NumAlphaOrbs) &&
				NearArrays(x->OrbOccupationB, y->OrbOccupationB, x->NumBetaOrbs), set + ": occupations");
		Check("orbitals", SameSymmetry(x->SymType, y->SymType, x->NumAlphaOrbs) &&
				SameSymmetry(x->SymTypeB, y->SymTypeB, x->NumBetaOrbs), set + ": symmetries");
		Check("orbitals", NearArrays(x->Vectors, y->Vectors, x->NumAlphaOrbs * x->NumBasisFunctions) &&
				NearArrays(x->VectorsB, y->VectorsB, x->NumBetaOrbs * x->NumBasisFunctions),
			  set + ": vectors");
	}
}

void CompareBasis(const std::string & name, const BasisSet * a, const BasisSet * b) {
	Check("basis", (a == nullptr) == (b == nullptr), name + ": basis set present");
	if (!a || !b) return;
	bool same = a->Shells.size() == b->Shells.size() && a->BasisMap == b->BasisMap &&
				a->NuclearCharge == b->NuclearCharge;
	for (size_t i = 0; same && i < a->Shells.size(); i++) {
		const BasisShell & x = a->Shells[i];
		const BasisShell & y = b->Shells[i];
		same = x.ShellType == y.ShellType && x.NumPrims == y.NumPrims &&
			   NearVectors(x.Exponent, y.Exponent) && NearVectors(x.NormCoef, y.NormCoef) &&
			   NearVectors(x.InputCoef, y.InputCoef);
	}
	Check("basis", same, name + ": basis set");
}

void CompareMolecules(const std::string & name, MoleculeData & a, MoleculeData & b) {
	const char * ta = CoreAccess::Description(a);
	const char * tb = CoreAccess::Description(b);
	Check("title", std::string(ta ? ta : "") == std::string(tb ? tb : ""),
		  name + ": title '" + (ta ? ta : "") + "' vs '" + (tb ? tb : "") + "'");
	Check("frames", a.GetNumFrames() == b.GetNumFrames(), name + ": frame count");
	if (a.GetNumFrames() != b.GetNumFrames()) return;
	CompareBasis(name, a.GetBasisSet(), b.GetBasisSet());
	InputData * ia = CoreAccess::InputOptions(a);
	InputData * ib = CoreAccess::InputOptions(b);
	Check("input-nosym", (ia == nullptr) == (ib == nullptr), name + ": input options present");
	if (ia && ib && ia->Data && ib->Data)
		Check("input-nosym", ia->Data->GetUseSym() == ib->Data->GetUseSym(), name + ": NoSym flag");
	for (long f = 1; f <= a.GetNumFrames(); f++) {
		a.SetCurrentFrame(f);
		b.SetCurrentFrame(f);
		Frame * fa = a.GetCurrentFramePtr();
		Frame * fb = b.GetCurrentFramePtr();
		CompareGeometry(name, f, *fa, *fb);
		CompareEnergies(name, f, *fa, *fb);
		CompareGradients(name, f, *fa, *fb);
		CompareVibrations(name, f, *fa, *fb);
		CompareOrbitals(name, f, *fa, *fb);
	}
}

/// Well-formedness of what the writer emits, without an XML library: names of
/// elements and attributes must be XML names, attribute values quoted, text
/// and values free of raw '<' and unescaped '&', and the tags must nest.
/// Returns an empty string, or what is wrong.
std::string WellFormednessProblem(const std::string & xml) {
	auto nameStart = [](char c) {return isalpha(static_cast<unsigned char>(c)) || c == '_' || c == ':';};
	auto nameChar = [&](char c) {return nameStart(c) || isdigit(static_cast<unsigned char>(c)) || c == '-' || c == '.';};
	auto isName = [&](const std::string & n) {
		if (n.empty() || !nameStart(n[0])) return false;
		for (char c : n) if (!nameChar(c)) return false;
		return true;
	};
	auto escapeOk = [](const std::string & text, size_t from, size_t to) {
		for (size_t i = from; i < to; i++) {
			if (text[i] == '<') return false;
			if (text[i] == '&') {
				static const char * known[] = {"amp;", "lt;", "gt;", "quot;", "apos;", "#"};
				bool ok = false;
				for (const char * k : known) ok = ok || text.compare(i + 1, strlen(k), k) == 0;
				if (!ok) return false;
			}
		}
		return true;
	};
	std::vector<std::string> open;
	size_t i = 0;
	while (i < xml.size()) {
		const size_t lt = xml.find('<', i);
		const size_t textEnd = lt == std::string::npos ? xml.size() : lt;
		if (!escapeOk(xml, i, textEnd)) return "unescaped text near byte " + std::to_string(i);
		if (lt == std::string::npos) break;
		if (xml.compare(lt, 2, "<?") == 0 || xml.compare(lt, 2, "<!") == 0) {
			i = xml.find('>', lt);
			if (i == std::string::npos) return "unterminated declaration";
			i++;
			continue;
		}
		size_t p = lt + 1;
		const bool closing = xml[p] == '/';
		if (closing) p++;
		size_t q = p;
		while (q < xml.size() && !isspace(static_cast<unsigned char>(xml[q])) && xml[q] != '>' && xml[q] != '/') q++;
		const std::string tag = xml.substr(p, q - p);
		if (!isName(tag)) return "invalid element name '" + tag + "'";
		if (closing) {
			if (open.empty() || open.back() != tag) return "closing tag </" + tag + "> does not match";
			open.pop_back();
		} else {
			bool selfClosed = false;
			for (;;) {
				while (q < xml.size() && isspace(static_cast<unsigned char>(xml[q]))) q++;
				if (q >= xml.size()) return "unterminated tag <" + tag;
				if (xml[q] == '>') {q++; break;}
				if (xml[q] == '/') {selfClosed = true; q++; continue;}
				size_t eq = q;
				while (eq < xml.size() && xml[eq] != '=' && xml[eq] != '>' &&
						!isspace(static_cast<unsigned char>(xml[eq]))) eq++;
				const std::string attr = xml.substr(q, eq - q);
				if (!isName(attr)) return "invalid attribute name '" + attr + "' in <" + tag + ">";
				if (eq >= xml.size() || xml[eq] != '=' || eq + 1 >= xml.size() ||
						(xml[eq + 1] != '"' && xml[eq + 1] != '\''))
					return "attribute '" + attr + "' has no quoted value";
				const size_t end = xml.find(xml[eq + 1], eq + 2);
				if (end == std::string::npos || !escapeOk(xml, eq + 2, end))
					return "bad value of attribute '" + attr + "' in <" + tag + ">";
				q = end + 1;
			}
			if (!selfClosed) open.push_back(tag);
		}
		i = q > lt ? q : lt + 1;
		if (closing) {	// skip to the end of the closing tag
			const size_t gt = xml.find('>', lt);
			if (gt == std::string::npos) return "unterminated closing tag";
			i = gt + 1;
		}
	}
	if (!open.empty()) return "unclosed element <" + open.back() + ">";
	return std::string();
}

/// First line that differs, for the failure message.
std::string FirstDifference(const std::string & a, const std::string & b) {
	std::istringstream ia(a), ib(b);
	std::string la, lb;
	for (long line = 1;; line++) {
		bool ha = static_cast<bool>(std::getline(ia, la));
		bool hb = static_cast<bool>(std::getline(ib, lb));
		if (!ha && !hb) return "none";
		if (ha != hb || la != lb) {
			if (la.size() > 120) la.resize(120);
			if (lb.size() > 120) lb.resize(120);
			return "line " + std::to_string(line) + ": '" + la + "' vs '" + lb + "'";
		}
	}
}

void RoundTripInput(const std::string & source, const std::string & relative) {
	const std::string name = relative.substr(relative.find_last_of('/') + 1);
	MoleculeData original(NULL);
	if (!ReadInput(source + "/" + relative, original)) {
		printf("skip %s: the reader does not open it (as in the golden test)\n", name.c_str());
		return;
	}
	const std::string first = WriteCML(original);
	Check("write", !first.empty(), name + ": CML written");
	const std::string problem = WellFormednessProblem(first);
	Check("well-formed", problem.empty(), name + ": " + problem);
	MoleculeData copy(NULL);
	const bool read = ReadCML(first, copy, true);
	Check("read", read, name + ": CML read back");
	if (!read) return;
	const long shown = copy.GetCurrentFrame();	// the comparison walks the frames
	CompareMolecules(name, original, copy);
	copy.SetCurrentFrame(shown);
	const std::string second = WriteCML(copy);
	Check("write-stable", first == second,
		  name + ": write after read differs at " + FirstDifference(first, second));
}

std::vector<std::string> ReadManifest(const std::string & source) {
	std::vector<std::string> inputs;
	std::ifstream manifest(source + "/tests/golden/manifest.txt");
	std::string line;
	while (std::getline(manifest, line)) {
		line = line.substr(0, line.find('#'));
		std::istringstream words(line);
		std::string path;
		if (words >> path) inputs.push_back(path);
	}
	return inputs;
}

/// Preferences must survive the trip: a changed flag, and every colour.
void CheckPreferences(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/samples/water.log", data)) {
		Check("prefs", false, "water.log reads for the preference test");
		return;
	}
	const RGBColor savedColor = *gPreferences->GetGradientColorLoc();
	const bool savedWireframe = gPreferences->DrawWireFrame();

	gPreferences->DrawWireFrame(true);
	const std::string text = WriteCML(data);
	gPreferences->DrawWireFrame(false);
	MoleculeData copy(NULL);
	Check("prefs", ReadCML(text, copy, true) && gPreferences->DrawWireFrame(), "wireframe flag survives");
	// readPrefs=false must leave the preferences alone.
	gPreferences->DrawWireFrame(false);
	MoleculeData copy2(NULL);
	Check("prefs", ReadCML(text, copy2, false) && !gPreferences->DrawWireFrame(),
		  "readPrefs=false keeps the preferences");

	// A colour goes through the file as a decimal number: any 16-bit value
	// must come back unchanged, and a second trip must not move it either.
	long drifted = 0;
	unsigned short firstDrift = 0;
	for (unsigned long v = 0; v <= 65535; v += 61) {
		RGBColor * color = gPreferences->GetGradientColorLoc();
		color->red = static_cast<unsigned short>(v);
		color->green = static_cast<unsigned short>(65535 - v);
		color->blue = static_cast<unsigned short>((v * 7) & 0xFFFF);
		const RGBColor wanted = *color;
		const std::string one = WriteCML(data);
		MoleculeData trip(NULL);
		ReadCML(one, trip, true);
		const RGBColor got = *gPreferences->GetGradientColorLoc();
		if (got.red != wanted.red || got.green != wanted.green || got.blue != wanted.blue) {
			if (!drifted) firstDrift = static_cast<unsigned short>(v);
			drifted++;
		}
	}
	Check("colours", drifted == 0, std::to_string(drifted) + " gradient colours changed in one round trip, first at red=" +
		  std::to_string(firstDrift));
	*gPreferences->GetGradientColorLoc() = savedColor;
	gPreferences->DrawWireFrame(savedWireframe);
}

/// A RMS or maximum of exactly 0 is a value, not "not available".
void CheckGradientSummaryValues(const std::string & source) {
	const float values[][2] = {{0.0f, 0.0f}, {1.23456789e-3f, 0.987654321f}, {3.0e-12f, 17.0f}};
	for (const auto & v : values) {
		MoleculeData data(NULL);
		if (!ReadInput(source + "/tests/golden/inputs/gamess/exam02.log", data)) {
			Check("gradient-summary", false, "exam02.log reads for the gradient summary test");
			return;
		}
		data.SetCurrentFrame(1);
		GradientData * gradient = CoreAccess::Gradient(*data.GetCurrentFramePtr());
		if (!gradient) {
			Check("gradient-summary", false, "exam02.log frame 1 has a gradient");
			return;
		}
		gradient->SetRMS(v[0]);
		gradient->SetMaximum(v[1]);
		MoleculeData copy(NULL);
		const std::string text = WriteCML(data);
		const bool read = ReadCML(text, copy, false);
		copy.SetCurrentFrame(1);
		Frame * frame = copy.GetCurrentFramePtr();
		char what[96];
		snprintf(what, sizeof what, "summary %.9g / %.9g survives", v[0], v[1]);
		Check("gradient-summary", read && frame && frame->HasRMSGradient() && frame->HasMaxGradient() &&
				frame->GetRMSGradient() == v[0] && frame->GetMaxGradient() == v[1], what);
	}
}

/// Files saved before the fix carry the vibration symmetry labels in an array
/// titled "invalid"; they must still load.
void CheckLegacySymmetryTitle(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/tests/golden/inputs/gamess/exam10.log", data)) {
		Check("vib-symmetry-legacy", false, "exam10.log reads");
		return;
	}
	std::string text = WriteCML(data);
	const std::string current = "title=\"Symmetry\" size=";
	const size_t at = text.find(current);
	Check("vib-symmetry-legacy", at != std::string::npos, "the labels are written as 'Symmetry'");
	if (at == std::string::npos) return;
	text.replace(at, current.size(), "title=\"invalid\" size=");
	MoleculeData copy(NULL);
	data.SetCurrentFrame(1);
	const VibRec * original = CoreAccess::Vibs(*data.GetCurrentFramePtr());
	bool read = ReadCML(text, copy, false);
	copy.SetCurrentFrame(1);
	const VibRec * legacy = read ? CoreAccess::Vibs(*copy.GetCurrentFramePtr()) : nullptr;
	Check("vib-symmetry-legacy", legacy && original && !original->Symmetry.empty() &&
			legacy->Symmetry == original->Symmetry && legacy->Frequencies == original->Frequencies,
		  "labels titled 'invalid' still load, and are not mixed into the frequencies");
}

/// The symmetry list of an orbital set read from hand-edited CML: more entries than
/// orbitals, a label longer than kMaxSymLabelLength, and a list that ends early or without the
/// trailing space the writer adds. Excess entries are ignored and long labels are cut; the other
/// labels stay empty.
void CheckSymmetryListParsing(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/samples/water.log", data)) {
		Check("orbital-symmetry-list", false, "water.log reads");
		return;
	}
	const std::string text = WriteCML(data);
	const std::string title = "title=\"Symmetries\" size=\"";
	const size_t at = text.find(title);
	const size_t open = (at == std::string::npos) ? at : text.find('>', at);
	const size_t close = (open == std::string::npos) ? open : text.find("</", open);
	Check("orbital-symmetry-list", close != std::string::npos, "the symmetries are written");
	if (close == std::string::npos) return;
	const long count = atol(text.c_str() + at + title.size());
	Check("orbital-symmetry-list", count >= 3, "the orbital set has at least 3 orbitals");
	if (count < 3) return;

	auto parse = [&](const std::string & list, std::vector<std::string> & symbols) {
		std::string edited(text);
		edited.replace(open + 1, close - open - 1, list);
		MoleculeData copy(NULL);
		if (!ReadCML(edited, copy, false)) return false;
		const auto & sets = copy.GetCurrentFramePtr()->GetOrbitalSetVector();
		if (sets.empty()) return false;
		symbols = sets[0]->SymType;
		return symbols.size() == static_cast<size_t>(count);
	};
	std::vector<std::string> symbols;
	const std::string longLabel(kMaxSymLabelLength + 5, 'L');
	const std::string cut(kMaxSymLabelLength, 'L');

	// More entries than orbitals, the first one too long.
	std::string list = longLabel;
	for (long i = 1; i < count + 3; i++) list += " B" + std::to_string(i) + " ";
	Check("orbital-symmetry-list",
		  parse(list, symbols) && symbols[0] == cut && symbols[1] == "B1" &&
			  symbols[count - 1] == "B" + std::to_string(count - 1),
		  "excess entries are ignored and a label over the limit is cut");

	// Exactly as many entries as orbitals, the last one too long and not followed by a space.
	list.clear();
	for (long i = 0; i < count - 1; i++) list += "A" + std::to_string(i) + " ";
	list += longLabel;
	Check("orbital-symmetry-list",
		  parse(list, symbols) && symbols[0] == "A0" && symbols[count - 1] == cut,
		  "a long last label without a trailing space is cut");

	// Fewer entries than orbitals.
	Check("orbital-symmetry-list",
		  parse("A1 B2", symbols) && symbols[1] == "B2" && symbols[2].empty(),
		  "a short list leaves the remaining labels empty");
}

/// The typed energies no golden input has: each comes back as its own type and
/// leaves the main energy alone.
void CheckTypedEnergies(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/samples/water.log", data)) {
		Check("typed-energies", false, "water.log reads");
		return;
	}
	const TypeOfEnergy types[] = {TypeOfEnergy::RHFEnergy,   TypeOfEnergy::UHFEnergy,
								  TypeOfEnergy::DFTEnergy,   TypeOfEnergy::PT2Energy,
								  TypeOfEnergy::CCSDEnergy,  TypeOfEnergy::CCSDPTPEnergy,
								  TypeOfEnergy::ROHFEnergy,  TypeOfEnergy::GVBEnergy,
								  TypeOfEnergy::MCSCFEnergy, TypeOfEnergy::CIEnergy};
	Frame & frame = *data.GetCurrentFramePtr();
	frame.SetEnergy(-70.0);
	double value = -71.0;
	for (TypeOfEnergy type : types) frame.SetEnergy(value -= 1.0, type);

	MoleculeData copy(NULL);
	const bool read = ReadCML(WriteCML(data), copy, false);
	Check("typed-energies", read, "the CML reads back");
	if (!read) return;
	copy.SetCurrentFrame(1);
	const Frame & back = *copy.GetCurrentFramePtr();
	Check("typed-energies", back.GetEnergy() == -70.0, "the main energy is unchanged");
	value = -71.0;
	for (TypeOfEnergy type : types) {
		value -= 1.0;
		Check("typed-energies", back.GetEnergy(type) == value,
			  "energy of type " + std::to_string(static_cast<int>(type)));
	}
}

/// A carbon set to no bonds, with no lone pairs or other attribute, must not come
/// back with the element's four.
void CheckZeroCoordination() {
	MoleculeData data(NULL);
	data.NewAtom(6, CPoint3D(0.0f, 0.0f, 0.0f));
	data.GetCurrentFramePtr()->GetAtom(0).SetCoordinationNumber(0);

	MoleculeData copy(NULL);
	const bool read = ReadCML(WriteCML(data), copy, false);
	Check("zero-coordination", read && copy.GetCurrentFramePtr()->GetNumAtoms() == 1,
		  "the CML reads back");
	if (!read || copy.GetCurrentFramePtr()->GetNumAtoms() != 1) return;
	Check("zero-coordination", copy.GetCurrentFramePtr()->GetAtom(0).GetCoordinationNumber() == 0,
		  "a coordination number of zero survives");
}

/// Reads CML text edited by hand so that the normal modes do not fit. The
/// reader must give up on the modes, not on the file, and must not divide by
/// zero or read an unset count.
void CheckBadNormalModes(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/samples/water.log", data)) {
		Check("bad-normal-modes", false, "water.log reads");
		return;
	}
	const std::string good = WriteCML(data);
	const std::string modesTitle = "title=\"Normal Modes\"";
	const size_t modes = good.find(modesTitle);
	const size_t modesEnd = good.find("</matrix>", modes);
	Check("bad-normal-modes", modes != std::string::npos && modesEnd != std::string::npos,
		  "the written file has a normal mode matrix");
	if (modes == std::string::npos || modesEnd == std::string::npos) return;

	// Values missing at the end of the matrix: 27 rows promised, 26.3 given.
	std::string truncated = good;
	truncated.erase(truncated.rfind(' ', modesEnd - 2), modesEnd - truncated.rfind(' ', modesEnd - 2));
	// Text that stops in the middle of a row, and text that is not numbers.
	std::string garbled = good;
	garbled.replace(good.find(">", modes) + 1, 12, "not numbers ");
	for (const std::string * text : {&truncated, &garbled}) {
		MoleculeData copy(NULL);
		const bool read = ReadCML(*text, copy, false);
		copy.SetCurrentFrame(1);
		const VibRec * vibs = read ? CoreAccess::Vibs(*copy.GetCurrentFramePtr()) : nullptr;
		Check("bad-normal-modes", read && vibs && vibs->NormMode.empty(),
			  "bad normal mode text is dropped, the file still opens");
	}

	// No atoms in the molecule, but modes for 9 of them.
	std::string empty = good;
	const size_t atoms = empty.find("<atomArray>");
	const size_t atomsEnd = empty.find("</bondArray>", atoms);
	Check("bad-normal-modes", atoms != std::string::npos && atomsEnd != std::string::npos,
		  "the written file has an atom and a bond array");
	if (atoms == std::string::npos || atomsEnd == std::string::npos) return;
	empty.erase(atoms, atomsEnd + std::string("</bondArray>").size() - atoms);
	MoleculeData copy(NULL);
	ReadCML(empty, copy, false);	// whether it opens is not the point; it must not crash
	copy.SetCurrentFrame(1);
	const Frame * frame = copy.GetCurrentFramePtr();
	const VibRec * vibs = frame ? CoreAccess::Vibs(*frame) : nullptr;
	Check("bad-normal-modes", !vibs || vibs->NormMode.empty(), "modes without atoms are dropped");
}

/// Files saved before the attribute became NumberModes carry "Number Modes",
/// which is not an XML name; our reader still has to load them.
void CheckLegacyModesAttribute(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/samples/water.log", data)) {
		Check("legacy-number-modes", false, "water.log reads");
		return;
	}
	std::string text = WriteCML(data);
	const size_t at = text.find(" NumberModes=\"");
	Check("legacy-number-modes", at != std::string::npos, "the modes count is written as NumberModes");
	if (at == std::string::npos) return;
	text.replace(at, std::string(" NumberModes=").size(), " Number Modes=");
	MoleculeData copy(NULL);
	const bool read = ReadCML(text, copy, false);
	copy.SetCurrentFrame(1);
	data.SetCurrentFrame(1);
	const VibRec * a = CoreAccess::Vibs(*data.GetCurrentFramePtr());
	const VibRec * b = read ? CoreAccess::Vibs(*copy.GetCurrentFramePtr()) : nullptr;
	Check("legacy-number-modes", a && b && a->NumModes == b->NumModes && NearVectors(a->Intensities, b->Intensities) &&
			a->NormMode.size() == b->NormMode.size() && a->Frequencies == b->Frequencies,
		  "a file with the old attribute name loads its vibrations");
}

/// Characters that XML reserves in a title must be escaped and come back.
void CheckTitleEscaping(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/samples/water.log", data)) {
		Check("well-formed", false, "water.log reads");
		return;
	}
	char title[] = "a & b < c > \"d\" 'e'";
	data.SetDescription(title);
	const std::string text = WriteCML(data);
	const std::string problem = WellFormednessProblem(text);
	Check("well-formed", problem.empty(), "title with reserved characters: " + problem);
	MoleculeData copy(NULL);
	Check("title", ReadCML(text, copy, false) && std::string(CoreAccess::Description(copy)) == title,
		  "title with reserved characters comes back");
}

int Report() {
	int failed = 0;
	for (const auto & entry : gGroups) {
		const GroupResult & g = entry.second;
		const bool known = !gStrict && kKnownBroken.count(entry.first);
		if (g.failures == 0) {
			if (known) {
				printf("FAIL: %s passes now; remove it from kKnownBroken\n", entry.first.c_str());
				failed++;
			} else {
				printf("ok  : %s (%d checks)\n", entry.first.c_str(), g.checks);
			}
		} else if (known) {
			printf("XFAIL: %s (%d of %d checks), e.g. %s\n", entry.first.c_str(), g.failures, g.checks,
				   g.firstFailure.c_str());
		} else {
			printf("FAIL: %s (%d of %d checks), e.g. %s\n", entry.first.c_str(), g.failures, g.checks,
				   g.firstFailure.c_str());
			failed++;
		}
	}
	return failed;
}

}  // namespace

/// One annotation of each kind survives a write and a read, in order.
void CheckAnnotations(const std::string & source) {
	MoleculeData data(NULL);
	if (!ReadInput(source + "/samples/water.log", data)) {
		Check("annotations", false, "water.log reads");
		return;
	}
	data.DeleteAllAnnotations();
	data.AddAnnotation(std::make_unique<AnnotationMarker>(0));
	data.AddAnnotation(std::make_unique<AnnotationLength>(0, 1));
	data.AddAnnotation(std::make_unique<AnnotationAngle>(1, 0, 2));
	data.AddAnnotation(std::make_unique<AnnotationDihedral>(0, 1, 2, 0));
	MoleculeData copy(NULL);
	const bool read = ReadCML(WriteCML(data), copy, true);
	Check("annotations", read && copy.GetAnnotationCount() == 4, "four annotations are read back");
	if (!read || copy.GetAnnotationCount() != 4) return;
	for (int i = 0; i < 4; i++) {
		const Annotation * a = data.GetAnnotation(i);
		const Annotation * b = copy.GetAnnotation(i);
		Check("annotations", a->getType() == b->getType() && a->getAtom(0) == b->getAtom(0),
			  "annotation " + std::to_string(i) + " keeps its kind and first atom");
	}
}

int main(int argc, char ** argv) {
	if (argc < 3) {
		fprintf(stderr, "usage: %s <MacMolPlt.Prefs.xml> <source directory> [--strict]\n", argv[0]);
		return 2;
	}
	gStrict = argc > 3 && std::string(argv[3]) == "--strict";
	if (!LoadTestPreferences(argv[1])) {
		fprintf(stderr, "default preferences did not load\n");
		return 2;
	}
	const std::string source(argv[2]);
	const std::vector<std::string> inputs = ReadManifest(source);
	Check("manifest", inputs.size() > 50, "the golden manifest lists the inputs");
	for (const std::string & input : inputs) RoundTripInput(source, input);
	CheckPreferences(source);
	CheckGradientSummaryValues(source);
	CheckLegacySymmetryTitle(source);
	CheckSymmetryListParsing(source);
	CheckTypedEnergies(source);
	CheckZeroCoordination();
	CheckBadNormalModes(source);
	CheckLegacyModesAttribute(source);
	CheckTitleEscaping(source);
	CheckAnnotations(source);
	return Report() == 0 ? 0 : 1;
}
