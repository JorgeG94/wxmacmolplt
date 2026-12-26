/*
 *  (c) 2026 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#include "QuasiAtomicOrbitals.h"

#include "Globals.h"
#include "MyTypes.h"
#include "Frame.h"
#include "OrbitalsInternal.h"

#include <algorithm>
#include <cmath>
#include <string_view>

namespace mmp {
namespace {

/// "O1", or nothing when it is not an element symbol and the number of one of the atoms.
std::optional<QuasiAtomicCenter> ParseCenter(std::string_view text, long numAtoms) {
	const auto isIn = [](char c, char first, char last) { return c >= first && c <= last; };
	std::size_t digits = 0;
	if (digits < text.size() && isIn(text[digits], 'A', 'Z')) digits++;
	if (digits < text.size() && digits > 0 && isIn(text[digits], 'a', 'z')) digits++;
	if (digits == 0 || digits == text.size()) return std::nullopt;
	long number = 0;
	for (const char c : text.substr(digits)) {
		if (!isIn(c, '0', '9')) return std::nullopt;
		number = 10 * number + (c - '0');
		if (number > numAtoms) return std::nullopt;
	}
	if (number < 1) return std::nullopt;
	return QuasiAtomicCenter{number - 1, std::string(text)};
}

/// Sets the kind and shell from the end of a label ("sigma", "p-lone", ...).
bool ParseKind(std::string_view text, QuasiAtomicOrbital & orbital) {
	static constexpr struct {
		std::string_view name;
		QuasiAtomicKind kind;
	} kNames[] = {{"sigma", QuasiAtomicKind::Sigma},
				  {"pi", QuasiAtomicKind::Pi},
				  {"radical", QuasiAtomicKind::Radical},
				  {"part-lone", QuasiAtomicKind::PartialLonePair},
				  {"part-empty", QuasiAtomicKind::PartlyEmpty},
				  {"empty_bnd", QuasiAtomicKind::BondingEmpty},
				  {"empty", QuasiAtomicKind::Empty},
				  {"unclassed", QuasiAtomicKind::Unclassified}};
	for (const auto & entry : kNames) {
		if (text != entry.name) continue;
		orbital.kind = entry.kind;
		return true;
	}
	if (text.size() < 2 || std::string_view("spdf?").find(text[0]) == std::string_view::npos)
		return false;
	const std::string_view rest = text.substr(1);
	if (rest == "-lone")
		orbital.kind = QuasiAtomicKind::LonePair;
	else if (rest == "-lone_bnd")
		orbital.kind = QuasiAtomicKind::BondingLonePair;
	else
		return false;
	orbital.shell = text[0] == '?' ? 0 : text[0];
	return true;
}

/// Reads "core", "O1_p-lone" or "O1-H2_sigma".
std::optional<QuasiAtomicOrbital> ParseLabel(std::string_view label, long numAtoms) {
	QuasiAtomicOrbital result;
	if (label == "core") {
		result.kind = QuasiAtomicKind::Core;
		return result;
	}
	const std::size_t kind = label.find('_');
	if (kind == std::string_view::npos || !ParseKind(label.substr(kind + 1), result))
		return std::nullopt;
	const std::string_view atoms = label.substr(0, kind);
	const std::size_t dash = atoms.find('-');
	result.center = ParseCenter(atoms.substr(0, dash), numAtoms);
	if (!result.center) return std::nullopt;
	if (dash != std::string_view::npos) {
		result.partner = ParseCenter(atoms.substr(dash + 1), numAtoms);
		if (!result.partner) return std::nullopt;
	}
	return result;
}

/// Whether a and b can be the two ends of one bond. A donated pair has a lone pair at one end and
/// an empty orbital at the other, or a bond orbital if only one end passes the limit.
bool KindsFit(QuasiAtomicKind a, QuasiAtomicKind b) {
	const auto isDative = [](QuasiAtomicKind kind) {
		return kind == QuasiAtomicKind::BondingLonePair || kind == QuasiAtomicKind::BondingEmpty;
	};
	const auto isBond = [&](QuasiAtomicKind kind) {
		return kind == QuasiAtomicKind::Sigma || kind == QuasiAtomicKind::Pi || isDative(kind);
	};
	return isBond(a) && isBond(b) && (a == b || isDative(a) || isDative(b));
}

struct BondPoint {
	CPoint3D position; ///< Bohr
	bool middle;       ///< about as far from one atom as from the other
};

/// A cube of points around the middle of a bond, large enough to tell which lobes meet.
std::vector<BondPoint> PointsAround(const CPoint3D & a, const CPoint3D & b) {
	constexpr int kHalf = 4; // steps from the center to a face
	const auto distance = [](const CPoint3D & p, const CPoint3D & q) {
		return std::hypot(p.x - q.x, p.y - q.y, p.z - q.z);
	};
	const float length = distance(a, b);
	const float step = 0.75f * length / kHalf;
	std::vector<BondPoint> points;
	for (int i = -kHalf; i <= kHalf; i++)
		for (int j = -kHalf; j <= kHalf; j++)
			for (int k = -kHalf; k <= kHalf; k++) {
				CPoint3D p(0.5f * (a.x + b.x) + step * i, 0.5f * (a.y + b.y) + step * j,
						   0.5f * (a.z + b.z) + step * k);
				const bool middle = std::fabs(distance(p, a) - distance(p, b)) < 0.25f * length;
				p.x *= kAng2BohrConversion;
				p.y *= kAng2BohrConversion;
				p.z *= kAng2BohrConversion;
				points.push_back({p, middle});
			}
	return points;
}

} // namespace

std::vector<QuasiAtomicOrbital> QuasiAtomicOrbitalsOf(const OrbitalRec & orbitals, long numAtoms) {
	std::vector<QuasiAtomicOrbital> result;
	const long count = orbitals.getNumAlphaOrbitals();
	if (count <= 0 || orbitals.getNumBetaOrbitals() > 0 ||
		orbitals.SymType.size() < static_cast<std::size_t>(count))
		return result;
	bool anyQuasiAtomic = false;
	for (long i = 0; i < count; i++) {
		std::optional<QuasiAtomicOrbital> orbital = ParseLabel(orbitals.SymType[i], numAtoms);
		if (!orbital) return {};
		anyQuasiAtomic = anyQuasiAtomic || orbital->center;
		result.push_back(std::move(*orbital));
	}
	if (!anyQuasiAtomic) result.clear();
	return result;
}

std::string KindName(const QuasiAtomicOrbital & orbital) {
	const std::string shell = orbital.shell ? std::string(1, orbital.shell) + " " : std::string();
	switch (orbital.kind) {
		case QuasiAtomicKind::Core:
			return "core";
		case QuasiAtomicKind::Sigma:
			return "sigma bond";
		case QuasiAtomicKind::Pi:
			return "pi bond";
		case QuasiAtomicKind::LonePair:
			return shell + "lone pair";
		case QuasiAtomicKind::BondingLonePair:
			return shell + "lone pair in a bond";
		case QuasiAtomicKind::Radical:
			return "radical";
		case QuasiAtomicKind::PartialLonePair:
			return "partial lone pair";
		case QuasiAtomicKind::PartlyEmpty:
			return "partly empty";
		case QuasiAtomicKind::BondingEmpty:
			return "empty, in a bond";
		case QuasiAtomicKind::Empty:
			return "empty";
		case QuasiAtomicKind::Unclassified:
			break;
	}
	return "not classified";
}

std::optional<BondPartner> FindBondPartner(const std::vector<QuasiAtomicOrbital> & quaos,
										   std::size_t index, const Frame & frame,
										   const OrbitalRec & orbitals, const BasisSet & basis) {
	if (index >= quaos.size() || !quaos[index].center || !quaos[index].partner) return std::nullopt;
	const QuasiAtomicOrbital & orbital = quaos[index];
	const long atom = orbital.center->atom, other = orbital.partner->atom;
	const std::size_t functions = static_cast<std::size_t>(basis.GetNumBasisFuncs(false));
	if (atom == other || atom >= frame.GetNumAtoms() || other >= frame.GetNumAtoms() ||
		orbitals.Vectors.size() < quaos.size() * functions)
		return std::nullopt;

	std::vector<std::size_t> candidates;
	const auto collect = [&](bool sameKind, bool namesThisAtom) {
		if (!candidates.empty()) return;
		for (std::size_t i = 0; i < quaos.size(); i++) {
			const QuasiAtomicOrbital & end = quaos[i];
			if (!end.center || end.center->atom != other || !end.partner) continue;
			if (!KindsFit(orbital.kind, end.kind) || (sameKind && orbital.kind != end.kind))
				continue;
			if (!namesThisAtom || end.partner->atom == atom) candidates.push_back(i);
		}
	};
	collect(true, true);
	collect(false, true);
	// An orbital in several bonds (the pi orbitals of benzene) names only the strongest, which can
	// be with a third atom.
	collect(true, false);
	if (candidates.empty()) return std::nullopt;

	const CPoint3D here = frame.GetAtomData()[atom].Position,
				   there = frame.GetAtomData()[other].Position;
	const std::vector<BondPoint> points = PointsAround(here, there);
	const auto values = [&](std::size_t i) {
		std::vector<float> result;
		for (const BondPoint & point : points)
			result.push_back(CalculateMOAmplitude(
				point.position.x, point.position.y, point.position.z, frame.GetAtomData(), &basis,
				&orbitals.Vectors[i * functions], frame.GetNumAtoms(), false));
		return result;
	};
	const std::vector<float> mine = values(index);
	std::optional<BondPartner> result;
	double most = -1.0;
	for (const std::size_t candidate : candidates) {
		const std::vector<float> theirs = values(candidate);
		double shared = 0.0, size = 0.0, sum = 0.0;
		for (std::size_t i = 0; i < mine.size(); i++) {
			const double a = mine[i], b = theirs[i];
			shared += a * a * b * b;
			size += b * b * b * b;
			// The orbitals are orthogonal: near the atoms, one has a tail of the other sign.
			if (points[i].middle) sum += a * b;
		}
		const double score = size > 0.0 ? shared / std::sqrt(size) : 0.0;
		if (score <= most) continue;
		most = score;
		result = BondPartner{candidate, sum < 0.0};
	}
	return result;
}

} // namespace mmp
