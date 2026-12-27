#include "TransitionStateCheck.h"

#include "Frame.h"
#include "Math3D.h"
#include "MoleculeData.h"
#include "Prefs.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

namespace mmp {

namespace {

using Vector = std::array<double, 3>;
using Vectors = std::vector<Vector>;

/// A bond moves with the mode if its length changes by more than this part of what the
/// atom moving most does. Bonds beside a reaction change by a few hundredths.
const double kMoves = 0.15;
/// Of all that a mode does to the bonds, the part that may go against the reaction.
const double kMostAgainst = 0.1;
/// Cosines between a mode and the way to a structure: from the first it leads there, below
/// the second it does not. The way is curved, so they stay below 1.
const double kLeads = 0.4;
const double kDoesNotLead = 0.15;

Vector AsVector(const CPoint3D & p) { return {p.x, p.y, p.z}; }

double Dot(const Vectors & a, const Vectors & b) {
	double sum = 0.0;
	for (std::size_t i = 0; i < a.size(); i++)
		for (std::size_t k = 0; k < 3; k++) sum += a[i][k] * b[i][k];
	return sum;
}

double Cosine(const Vectors & a, const Vectors & b) {
	const double lengths = std::sqrt(Dot(a, a) * Dot(b, b));
	return lengths > 1.0e-12 ? Dot(a, b) / lengths : 0.0;
}

std::vector<double> RootMasses(const ::Frame & frame, const WinPrefs & prefs) {
	std::vector<double> roots;
	for (const mpAtom & atom : frame.GetAtoms())
		roots.push_back(prefs.GetSqrtAtomMass(atom.GetType() - 1));
	return roots;
}

/// The mass-weighted translations and rotations of the frame, orthonormal.
std::vector<Vectors> RigidMotions(const ::Frame & frame, const std::vector<double> & rootMasses) {
	const std::size_t count = rootMasses.size();
	Vectors places;
	Vector center = {0.0, 0.0, 0.0};
	double mass = 0.0;
	for (std::size_t i = 0; i < count; i++) {
		places.push_back(AsVector(frame.GetAtoms()[i].Position));
		const double atomMass = rootMasses[i] * rootMasses[i];
		for (std::size_t k = 0; k < 3; k++) center[k] += atomMass * places[i][k];
		mass += atomMass;
	}
	std::vector<Vectors> motions;
	for (std::size_t axis = 0; axis < 6; axis++) {
		Vectors motion(count, Vector{0.0, 0.0, 0.0});
		for (std::size_t i = 0; i < count; i++) {
			if (axis < 3) {
				motion[i][axis] = rootMasses[i];
			} else {
				const std::size_t a = (axis - 2) % 3, b = (axis - 1) % 3;
				motion[i][a] = -rootMasses[i] * (places[i][b] - center[b] / mass);
				motion[i][b] = rootMasses[i] * (places[i][a] - center[a] / mass);
			}
		}
		const double before = Dot(motion, motion);
		for (const Vectors & other : motions) {
			const double part = Dot(motion, other);
			for (std::size_t i = 0; i < count; i++)
				for (std::size_t k = 0; k < 3; k++) motion[i][k] -= part * other[i][k];
		}
		const double left = Dot(motion, motion);
		// Nothing is left of the turn of a linear molecule about its axis
		if (!(left > 1.0e-6 * before) || !(left > 0.0)) continue;
		for (Vector & vector : motion)
			for (double & value : vector) value /= std::sqrt(left);
		motions.push_back(std::move(motion));
	}
	return motions;
}

/// The way from the transition state to an end that is laid on it.
Vectors WayTo(const ::Frame & end, const ::Frame & transition) {
	std::vector<CPoint3D> points, targets;
	for (const mpAtom & atom : end.GetAtoms()) points.push_back(atom.Position);
	for (const mpAtom & atom : transition.GetAtoms()) targets.push_back(atom.Position);
	Matrix4D transform;
	Superposition(points, targets, transform);
	Vectors way;
	for (std::size_t i = 0; i < points.size(); i++) {
		CPoint3D placed;
		Rotate3DPt(transform, points[i], &placed);
		way.push_back(AsVector(placed - targets[i]));
	}
	return way;
}

double Length(const ::Frame & frame, const BondChange & bond) {
	return (frame.GetAtom(bond.atom1).Position - frame.GetAtom(bond.atom2).Position).Magnitude();
}

/// The match of a mode by the bonds that change, whose rates are those along the vectors as
/// they are; turns the rates to the product's direction.
void CompareBonds(ModeCheck & check) {
	double along = 0.0, all = 0.0;
	std::size_t moving = 0;
	for (const ModeBond & bond : check.bonds) {
		if (!bond.moves) continue;
		moving++;
		along += bond.change.forms ? -bond.rate : bond.rate;
		all += std::fabs(bond.rate);
	}
	check.forward = along >= 0.0;
	if (!check.forward)
		for (ModeBond & bond : check.bonds) bond.rate = -bond.rate;
	if (moving == 0) return;
	const double against = 0.5 * (1.0 - std::fabs(along) / all);
	if (against < 1.0e-9 && moving == check.bonds.size())
		check.match = ModeMatch::Connects;
	else if (against <= kMostAgainst)
		check.match = ModeMatch::Partly;
}

void CompareWays(ModeCheck & check, const Vectors & moves, const Vectors & toProduct,
				 const Vectors & toReactant) {
	check.toProduct = Cosine(moves, toProduct);
	check.toReactant = Cosine(moves, toReactant);
	check.forward = check.toProduct >= check.toReactant;
	if (!check.forward) {
		check.toProduct = -check.toProduct;
		check.toReactant = -check.toReactant;
	}
	const double weaker = std::min(check.toProduct, -check.toReactant);
	const double stronger = std::max(check.toProduct, -check.toReactant);
	if (weaker >= kLeads)
		check.match = ModeMatch::Connects;
	else if (stronger >= kLeads && weaker >= kDoesNotLead)
		check.match = ModeMatch::Partly;
}

} // namespace

std::vector<long> ImaginaryModes(const ::Frame & frame, const WinPrefs & prefs) {
	const VibRec * const vibrations = frame.GetFrequencies();
	std::vector<long> modes;
	if (!vibrations) return modes;
	const std::vector<double> rootMasses = RootMasses(frame, prefs);
	const std::vector<Vectors> rigid = RigidMotions(frame, rootMasses);
	for (long mode = 0; mode < vibrations->GetNumModes(); mode++) {
		if (!(vibrations->GetFrequency(mode) < 0.0f)) continue;
		if (const CPoint3D * const vectors =
				vibrations->GetModeVectors(mode, frame.GetNumAtoms())) {
			Vectors moves;
			for (std::size_t i = 0; i < rootMasses.size(); i++)
				moves.push_back(AsVector(vectors[i]));
			double rigidPart = 0.0;
			for (const Vectors & motion : rigid) {
				const double part = Cosine(moves, motion);
				rigidPart += part * part;
			}
			if (rigidPart > 0.5) continue;
		}
		modes.push_back(mode);
	}
	std::stable_sort(modes.begin(), modes.end(), [vibrations](long a, long b) {
		return vibrations->GetFrequency(a) < vibrations->GetFrequency(b);
	});
	return modes;
}

ModeCheck CheckMode(const ::Frame & reactant, const ::Frame & product, const ::Frame & transition,
					long mode, const WinPrefs & prefs) {
	const VibRec * const vibrations = transition.GetFrequencies();
	const CPoint3D * const vectors =
		vibrations ? vibrations->GetModeVectors(mode, transition.GetNumAtoms()) : nullptr;
	if (!vectors || !SameAtoms(reactant, transition) || !SameAtoms(product, transition) ||
		!CanStartPath(reactant) || !CanStartPath(product) || !CanStartPath(transition))
		throw std::invalid_argument("CheckMode: no such mode, or not the same atoms");

	// The vectors are mass-weighted; how far the atoms go is not
	const std::vector<double> rootMasses = RootMasses(transition, prefs);
	Vectors moves;
	double farthest = 0.0;
	for (std::size_t i = 0; i < rootMasses.size(); i++) {
		Vector move = AsVector(vectors[i]);
		for (double & value : move) value /= rootMasses[i];
		farthest = std::max(farthest, std::hypot(move[0], move[1], move[2]));
		moves.push_back(move);
	}

	ModeCheck check;
	if (!(farthest > 0.0)) return check;
	for (const BondChange & change : BondChanges(reactant, product)) {
		ModeBond bond = {change,
						 Length(reactant, change),
						 Length(transition, change),
						 Length(product, change),
						 0.0,
						 false};
		const Vector axis = AsVector(transition.GetAtom(change.atom1).Position -
									 transition.GetAtom(change.atom2).Position);
		const double length = std::hypot(axis[0], axis[1], axis[2]);
		const Vector & move1 = moves[static_cast<std::size_t>(change.atom1)];
		const Vector & move2 = moves[static_cast<std::size_t>(change.atom2)];
		for (std::size_t k = 0; length > 0.0 && k < 3; k++)
			bond.rate += (move1[k] - move2[k]) * axis[k] / (length * farthest);
		bond.moves = std::fabs(bond.rate) >= kMoves;
		check.bonds.push_back(bond);
	}
	if (check.bonds.empty())
		CompareWays(check, moves, WayTo(product, transition), WayTo(reactant, transition));
	else
		CompareBonds(check);
	return check;
}

const ::Frame * InsertStructure(MoleculeData & data, long after, const ::Frame & source) {
	const ::Frame * const before = after < 0 ? nullptr : data.GetFrame(after);
	if (!before || source.GetNumAtoms() == 0 || !SameAtoms(*before, source))
		throw std::invalid_argument("InsertStructure: no frame with the same atoms");
	std::vector<mpAtom> atoms = source.GetAtoms();
	for (mpAtom & atom : atoms) atom.SetSelectState(false);
	data.SetCurrentFrame(after + 1); // counts from 1
	::Frame * const frame = data.AddFrame(source.GetNumAtoms(), source.GetNumBonds());
	frame->RestoreAtomsAndBonds(atoms, source.GetBonds(), source.GetSpecialAtomOffsets(),
								before->GetFrameFragmentation());
	if (const VibRec * const vibrations = source.GetFrequencies())
		frame->SetFrequencies(*vibrations);
	data.SuperimposeCurrentFrame(*before);
	return frame;
}

} // namespace mmp
