#include "ZMatrix.h"

#include "BFiles.h"
#include "Frame.h"
#include "GlobalExceptions.h"
#include "Internals.h"
#include "Math3D.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "UffParameters.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace mmp {

namespace {

/// The sine of the angle, about 3 degrees, below which three reference atoms are too close
/// to a line for a dihedral to be worth much.
const float kNearlyLinearSine = 0.05f;

const double kTetrahedralAngle = 109.47;
const double kTrigonalAngle = 120.0;

/// A new atom closer than this (Angstrom) to one it is not bonded to is in its place.
const float kLeastRoom = 0.9f;

using Neighbours = std::vector<std::vector<long>>;

CPoint3D PlaceOf(const Frame & frame, long atom) { return frame.GetAtom(atom).Position; }

float Distance(const Frame & frame, long a, long b) {
	return (PlaceOf(frame, a) - PlaceOf(frame, b)).Magnitude();
}

bool AreInLine(const Frame & frame, long a, long b, long c) {
	CPoint3D first = PlaceOf(frame, a) - PlaceOf(frame, b);
	CPoint3D second = PlaceOf(frame, c) - PlaceOf(frame, b);
	Normalize3D(&first);
	Normalize3D(&second);
	CPoint3D normal;
	CrossProduct3D(&first, &second, &normal);
	return normal.Magnitude() < kNearlyLinearSine;
}

/// The atoms bonded to each atom, ascending; hydrogen bonds do not count.
Neighbours BondedAtoms(const Frame & frame) {
	Neighbours result(static_cast<std::size_t>(frame.GetNumAtoms()));
	for (const Bond & bond : frame.GetBonds()) {
		if (bond.Order == BondOrder::kHydrogenBond) continue;
		result[static_cast<std::size_t>(bond.Atom1)].push_back(bond.Atom2);
		result[static_cast<std::size_t>(bond.Atom2)].push_back(bond.Atom1);
	}
	for (std::vector<long> & atoms : result) std::sort(atoms.begin(), atoms.end());
	return result;
}

/// Picks reference atoms one after the other among the first `limit` atoms.
class ReferencePicker {
public:
	ReferencePicker(const Frame & frame, long limit, long center)
		: frame_(frame), limit_(limit), center_(center) {}

	const std::vector<long> & Picked() const { return picked_; }

	/// Takes the first candidate that can be used; false if there is none.
	bool Take(const std::vector<long> & candidates) {
		for (long candidate : candidates) {
			if (!CanUse(candidate) || SpoilsDihedral(candidate)) continue;
			picked_.push_back(candidate);
			return true;
		}
		return false;
	}
	/// Takes the usable atom closest to the center; one in a line with the others only if
	/// all are.
	void TakeClosest() {
		long best = -1, bestInLine = -1;
		for (long atom = 0; atom < limit_; atom++) {
			if (!CanUse(atom)) continue;
			long & closest = SpoilsDihedral(atom) ? bestInLine : best;
			if (closest < 0 || Distance(frame_, atom, center_) < Distance(frame_, closest, center_))
				closest = atom;
		}
		if (best < 0) best = bestInLine;
		if (best >= 0) picked_.push_back(best);
	}

private:
	bool CanUse(long atom) const {
		return atom >= 0 && atom < limit_ &&
			   std::find(picked_.begin(), picked_.end(), atom) == picked_.end();
	}
	bool SpoilsDihedral(long atom) const {
		return picked_.size() == 2 && AreInLine(frame_, picked_[0], picked_[1], atom);
	}

	const Frame & frame_;
	long limit_;
	long center_;
	std::vector<long> picked_;
};

CPoint3D PlaceOf(const Frame & frame, const ZMatrixEntry & entry) {
	const long count = ReferenceCount(frame.GetNumAtoms());
	if (count == 0) return CPoint3D(0.0f, 0.0f, 0.0f);
	const CPoint3D bonded = PlaceOf(frame, entry.references[0]);
	const CPoint3D right(static_cast<float>(entry.values[0]), 0.0f, 0.0f);
	if (count == 1) return bonded + right;
	const CPoint3D angleAtom = PlaceOf(frame, entry.references[1]);
	const CPoint3D dihedralAtom =
		count > 2 ? PlaceOf(frame, entry.references[2]) : CPoint3D(0.0f, 0.0f, 0.0f);
	return PlaceByInternals(bonded, angleAtom, count > 2 ? &dihedralAtom : nullptr, entry.values[0],
							entry.values[1], entry.values[2], bonded + CPoint3D(0.0f, 1.0f, 0.0f));
}

/// The angle between the bonds of an atom, from the orders of those it has.
double AngleAt(const Frame & frame, long atom) {
	int doubles = 0;
	bool triple = false, aromatic = false;
	for (const Bond & bond : frame.GetBonds()) {
		if (bond.Atom1 != atom && bond.Atom2 != atom) continue;
		doubles += bond.Order == BondOrder::kDoubleBond;
		triple = triple || bond.Order == BondOrder::kTripleBond;
		aromatic = aromatic || bond.Order == BondOrder::kAromaticBond;
	}
	if (triple || doubles > 1) return 180.0;
	return (doubles || aromatic) ? kTrigonalAngle : kTetrahedralAngle;
}

double SingleBondRadius(int element) {
	const UffParameters * type = FirstUffType(element);
	return type ? type->radius : 1.0;
}

/// The single bonds a neutral atom of a main group element has; 0 for the others.
int UsualValence(int element) {
	switch (element) {
		case 1:
		case 9:
		case 17:
		case 35:
		case 53:
			return 1;
		case 8:
		case 16:
		case 34:
			return 2;
		case 5:
		case 7:
		case 13:
		case 15:
			return 3;
		case 6:
		case 14:
		case 32:
			return 4;
		default:
			return 0;
	}
}

std::string Upper(std::string text) {
	for (char & c : text) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
	return text;
}

std::vector<std::string> Words(const std::string & line) {
	std::istringstream stream(line);
	std::vector<std::string> words;
	for (std::string word; stream >> word;) words.push_back(word);
	return words;
}

/// The lines of text, with a space for each comma and tab.
std::vector<std::string> LinesOf(const std::string & text) {
	std::vector<std::string> lines(1);
	for (std::size_t i = 0; i < text.size(); i++) {
		if (text[i] == '\n' || text[i] == '\r') {
			if (text[i] == '\r' && i + 1 < text.size() && text[i + 1] == '\n') i++;
			lines.emplace_back();
		} else {
			lines.back() += (text[i] == ',' || text[i] == '\t') ? ' ' : text[i];
		}
	}
	return lines;
}

bool IsWholeNumber(const std::string & word) {
	const std::size_t start = (word[0] == '-' || word[0] == '+') ? 1 : 0;
	return word.size() > start &&
		   std::all_of(word.begin() + static_cast<std::ptrdiff_t>(start), word.end(),
					   [](unsigned char c) { return std::isdigit(c) != 0; });
}

bool IsVariableHeader(const std::string & line) {
	const std::string word = Upper(line);
	return word.find("VARIABLES") != std::string::npos ||
		   word.find("CONSTANTS") != std::string::npos;
}

/// "name value" and "name = value" as "name=value"; empty for anything else.
std::string AsAssignment(std::string line) {
	std::replace(line.begin(), line.end(), '=', ' ');
	const std::vector<std::string> words = Words(line);
	return words.size() < 2 ? std::string() : words[0] + "=" + words[1];
}

} // namespace

long ReferenceCount(long atomsBefore) { return std::clamp(atomsBefore, 0L, 3L); }

MOPacInternals & CurrentZMatrix(MoleculeData & data) {
	data.InitializeInternals();
	Internals & internals = *data.GetInternalCoordinates();
	if (!internals.GetMOPacStyle()) {
		internals.CreateMOPacInternals(3 * data.GetMaximumAtomCount());
		internals.GetMOPacStyle()->GuessInit(&data);
	}
	MOPacInternals & zmatrix = *internals.GetMOPacStyle();
	zmatrix.UpdateAtoms(&data);
	zmatrix.CartesiansToInternals(&data);
	return zmatrix;
}

bool SetZMatrixReference(MoleculeData & data, long atom, int part, long reference) {
	if (atom < 0 || atom >= data.GetCurrentFramePtr()->GetNumAtoms() || part < 0 ||
		part >= ReferenceCount(atom) || reference < 0 || reference >= atom)
		return false;
	MOPacInternals & zmatrix = CurrentZMatrix(data);
	const long before = zmatrix.GetConnection(atom, static_cast<short>(part));
	for (short other = 0; other < ReferenceCount(atom); other++)
		if (zmatrix.GetConnection(atom, other) == reference)
			zmatrix.SetConnection(atom, other, before);
	zmatrix.SetConnection(atom, static_cast<short>(part), reference);
	zmatrix.UpdateInternalValuesAtom(&data, atom);
	return true;
}

void ChooseReferencesFromBonds(MoleculeData & data) {
	MOPacInternals & zmatrix = CurrentZMatrix(data);
	const Frame & frame = *data.GetCurrentFramePtr();
	const Neighbours bonded = BondedAtoms(frame);
	const auto neighbours = [&bonded](long atom) -> const std::vector<long> & {
		return bonded[static_cast<std::size_t>(atom)];
	};
	// The atoms placed from the same two atoms, by the first of these
	Neighbours placedFrom(bonded.size());
	for (long atom = 1; atom < frame.GetNumAtoms(); atom++) {
		ReferencePicker picker(frame, atom, atom);
		if (!picker.Take(neighbours(atom))) picker.TakeClosest();
		const long first = picker.Picked()[0];
		if (atom > 1) {
			const std::vector<long> parent =
				first > 0 ? std::vector<long>{zmatrix.GetConnection(first, 0)}
						  : std::vector<long>();
			if (!picker.Take(parent) && !picker.Take(neighbours(first))) picker.TakeClosest();
		}
		if (atom > 2) {
			const long second = picker.Picked()[1];
			std::vector<long> siblings;
			for (long other : placedFrom[static_cast<std::size_t>(first)])
				if (other > 1 && zmatrix.GetConnection(other, 1) == second)
					siblings.push_back(other);
			if (!picker.Take(siblings) && !picker.Take(neighbours(second)) &&
				!picker.Take(neighbours(first)))
				picker.TakeClosest();
		}
		for (std::size_t part = 0; part < picker.Picked().size(); part++)
			zmatrix.SetConnection(atom, static_cast<short>(part), picker.Picked()[part]);
		placedFrom[static_cast<std::size_t>(first)].push_back(atom);
	}
	zmatrix.CartesiansToInternals(&data);
}

std::vector<long> AtomsWithoutDihedral(const MOPacInternals & zmatrix, const Frame & frame) {
	std::vector<long> result;
	const long atoms = std::min(zmatrix.GetNumAtoms(), frame.GetNumAtoms());
	for (long atom = 3; atom < atoms; atom++)
		if (AreInLine(frame, zmatrix.GetConnection(atom, 0), zmatrix.GetConnection(atom, 1),
					  zmatrix.GetConnection(atom, 2)))
			result.push_back(atom);
	return result;
}

long AtomToAddTo(const Frame & frame) {
	const long atoms = frame.GetNumAtoms();
	std::vector<int> valence(static_cast<std::size_t>(atoms), 0);
	for (const Bond & bond : frame.GetBonds()) {
		// An aromatic bond counts for one, which leaves a ring atom its substituent
		const int order = bond.Order == BondOrder::kHydrogenBond ? 0
						  : bond.Order == BondOrder::kDoubleBond ? 2
						  : bond.Order == BondOrder::kTripleBond ? 3
																 : 1;
		valence[static_cast<std::size_t>(bond.Atom1)] += order;
		valence[static_cast<std::size_t>(bond.Atom2)] += order;
	}
	for (long atom = atoms - 1; atom >= 0; atom--)
		if (valence[static_cast<std::size_t>(atom)] < UsualValence(frame.GetAtomType(atom)))
			return atom;
	return atoms - 1;
}

ZMatrixEntry SuggestAtom(const Frame & frame, int element, const std::vector<long> & picked) {
	ZMatrixEntry entry;
	const long atoms = frame.GetNumAtoms();
	const std::size_t count = static_cast<std::size_t>(ReferenceCount(atoms));
	if (count == 0) return entry;
	std::vector<long> references;
	for (long atom : picked)
		if (atom >= 0 && atom < atoms && references.size() < count &&
			std::find(references.begin(), references.end(), atom) == references.end())
			references.push_back(atom);
	if (references.empty()) references.push_back(AtomToAddTo(frame));

	const Neighbours bonded = BondedAtoms(frame);
	ReferencePicker picker(frame, atoms, references[0]);
	for (long atom : references) picker.Take({atom});
	const std::vector<long> & first = bonded[static_cast<std::size_t>(references[0])];
	if (picker.Picked().size() < 2 && count > 1 && !picker.Take(first)) picker.TakeClosest();
	if (picker.Picked().size() < 3 && count > 2) {
		const std::vector<long> & second = bonded[static_cast<std::size_t>(picker.Picked()[1])];
		if (!picker.Take(first) && !picker.Take(second)) picker.TakeClosest();
	}
	std::copy(picker.Picked().begin(), picker.Picked().end(), entry.references.begin());
	// Picked atoms that lie in a line are kept: the window says what is wrong with them
	std::copy(references.begin(), references.end(), entry.references.begin());

	entry.values[0] = SingleBondRadius(static_cast<int>(frame.GetAtomType(entry.references[0]))) +
					  SingleBondRadius(element);
	if (count > 1) entry.values[1] = AngleAt(frame, entry.references[0]);
	if (count > 2) {
		const auto choose = [&](const std::vector<double> & dihedrals) {
			float best = -1.0f;
			for (double dihedral : dihedrals) {
				ZMatrixEntry trial = entry;
				trial.values[2] = dihedral;
				const CPoint3D place = PlaceOf(frame, trial);
				float room = 1.0e10f;
				for (long atom = 0; atom < atoms; atom++)
					if (atom != entry.references[0])
						room = std::min(room, (PlaceOf(frame, atom) - place).Magnitude());
				if (room > best + 0.05f) {
					best = room;
					entry.values[2] = dihedral;
				}
			}
			return best;
		};
		// Where the bonds of the first atom leave a place or, if all are taken, anywhere
		const bool sibling =
			std::find(first.begin(), first.end(), entry.references[2]) != first.end();
		const bool flat = entry.values[1] == kTrigonalAngle;
		const std::vector<double> bondSites =
			sibling ? (flat ? std::vector<double>{180.0} : std::vector<double>{120.0, -120.0})
					: (flat ? std::vector<double>{180.0, 0.0}
							: std::vector<double>{180.0, 60.0, -60.0});
		if (choose(bondSites) < kLeastRoom)
			choose(
				{180.0, 120.0, -120.0, 60.0, -60.0, 0.0, 90.0, -90.0, 150.0, -150.0, 30.0, -30.0});
	}
	return entry;
}

void AddZMatrixAtom(MoleculeData & data, int element, const ZMatrixEntry & entry) {
	const long atom = data.GetCurrentFramePtr()->GetNumAtoms();
	const std::size_t count = static_cast<std::size_t>(ReferenceCount(atom));
	for (std::size_t i = 0; i < entry.references.size(); i++) {
		const long reference = entry.references[i];
		const bool wanted = i < count;
		const auto end = entry.references.begin() + static_cast<std::ptrdiff_t>(i);
		if (wanted != (reference >= 0) || reference >= atom ||
			(wanted && std::find(entry.references.begin(), end, reference) != end))
			throw std::invalid_argument("the reference atoms do not fit the frame");
	}
	const CPoint3D place = PlaceOf(*data.GetCurrentFramePtr(), entry);
	CurrentZMatrix(data); // before the atom: its own references are set here, not guessed
	data.NewAtom(element, place);
	MOPacInternals & zmatrix = *data.GetInternalCoordinates()->GetMOPacStyle();
	for (std::size_t i = 0; i < count; i++)
		zmatrix.SetConnection(atom, static_cast<short>(i), entry.references[i]);
	zmatrix.UpdateInternalValuesAtom(&data, atom);
	if (count) data.GetCurrentFramePtr()->AddBond(entry.references[0], atom);
}

std::unique_ptr<MoleculeData> ReadZMatrixText(const std::string & text, WinPrefs & prefs) {
	std::vector<std::string> lines = LinesOf(text);
	std::size_t line = 0;
	const auto isBlank = [&lines](std::size_t i) { return Words(lines[i]).empty(); };
	for (std::size_t i = 0; i < lines.size(); i++) {
		if (Upper(lines[i]).find("$DATA") == std::string::npos) continue;
		line = i + 3; // after the title and the point group
		break;
	}
	while (line < lines.size() && isBlank(line)) line++;
	if (line < lines.size()) { // the charge and multiplicity of a Gaussian input
		const std::vector<std::string> words = Words(lines[line]);
		if (words.size() == 2 && IsWholeNumber(words[0]) && IsWholeNumber(words[1])) line++;
	}
	// The lines before the atoms stay, so that an error names the line of the text
	const std::size_t start = line;
	std::string input;
	for (std::size_t i = 0; i < std::min(start, lines.size()); i++) input += lines[i] + "\n";
	const auto ends = [&lines](std::size_t i) {
		return Upper(lines[i]).find("$END") != std::string::npos;
	};
	for (; line < lines.size() && !isBlank(line) && !ends(line) && !IsVariableHeader(lines[line]);
		 line++)
		input += lines[line] + "\n";
	const long atoms = static_cast<long>(line - start);
	if (line < start || atoms < 1) throw DataError("there is no z-matrix in the text");
	// Such as Cartesian coordinates, or a z-matrix copied without its first lines
	if (Words(lines[start]).size() > 1)
		throw DataError("line " + std::to_string(start + 1) +
						": the first atom of a z-matrix has only its element: \"" + lines[start] +
						"\"");
	input += "\n";
	for (; line < lines.size() && !ends(line); line++) {
		if (isBlank(line) || IsVariableHeader(lines[line])) continue;
		const std::string assignment = AsAssignment(lines[line]);
		if (assignment.empty()) break;
		input += assignment + "\n";
	}
	input += " $END\n";

	BufferFile buffer(input.data(), static_cast<long>(input.size()));
	buffer.SkipnLines(static_cast<long>(start));
	auto data = std::make_unique<MoleculeData>(nullptr);
	data->SetupFrameMemory(atoms, 0);
	data->ParseZMatrix(&buffer, atoms, &prefs);
	Frame & frame = *data->GetCurrentFramePtr();
	if (frame.GetNumAtoms() < 1) throw DataError("the z-matrix has only dummy atoms");
	frame.SetBonds(&prefs, false, nullptr);
	return data;
}

bool CanApplyZMatrix(const MoleculeData & data, const MoleculeData & source) {
	const std::vector<mpAtom> & atoms = data.GetCurrentFramePtr()->GetAtoms();
	const std::vector<mpAtom> & from = source.GetCurrentFramePtr()->GetAtoms();
	return atoms.empty() || std::equal(atoms.begin(), atoms.end(), from.begin(), from.end(),
									   [](const mpAtom & a, const mpAtom & b) {
										   return a.GetType() == b.GetType();
									   });
}

bool ApplyZMatrix(MoleculeData & data, const MoleculeData & source, WinPrefs & prefs) {
	if (!CanApplyZMatrix(data, source)) return false;
	Frame & frame = *data.GetCurrentFramePtr();
	const Frame & from = *source.GetCurrentFramePtr();
	const long atoms = from.GetNumAtoms();
	const bool empty = frame.GetNumAtoms() == 0;
	if (empty) {
		for (long atom = 0; atom < atoms; atom++)
			data.NewAtom(from.GetAtomType(atom), PlaceOf(from, atom));
		for (const Bond & bond : from.GetBonds()) frame.AddBond(bond.Atom1, bond.Atom2, bond.Order);
	}
	const MOPacInternals * given = source.GetInternalCoordinates()
									   ? source.GetInternalCoordinates()->GetMOPacStyle()
									   : nullptr;
	MOPacInternals & zmatrix = CurrentZMatrix(data);
	for (long atom = 1; given && atom < atoms; atom++) {
		for (short part = 0; part < ReferenceCount(atom); part++) {
			zmatrix.SetConnection(atom, part, given->GetConnection(atom, part));
			zmatrix.SetValue(atom, part, given->GetValue(atom, part));
		}
	}
	if (!empty) zmatrix.InternalsToCartesians(&data, &prefs, 0);
	zmatrix.CartesiansToInternals(&data);
	return true;
}

} // namespace mmp
