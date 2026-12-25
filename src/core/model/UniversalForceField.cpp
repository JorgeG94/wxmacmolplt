#include "UniversalForceField.h"

#include "RayShapes.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace mmp {

namespace {

using rayshapes::Cross;
using rayshapes::Dot;
using rayshapes::Length;
using Vector = rayshapes::Vec3;

constexpr double kDegree = 3.14159265358979323846 / 180.0;
/// kcal/mol Angstrom, of the effective charges in the force constants
constexpr double kChargeConstant = 664.12;

Vector Position(const std::vector<double> & x, std::size_t atom) {
	return {x[3 * atom], x[3 * atom + 1], x[3 * atom + 2]};
}
void Add(std::vector<double> & gradient, std::size_t atom, const Vector & v) {
	gradient[3 * atom] += v.x;
	gradient[3 * atom + 1] += v.y;
	gradient[3 * atom + 2] += v.z;
}

/// Shorter than this, a bond has no direction and its angles no gradient.
constexpr double kShortest = 1.0e-6;

/// The cosine of the angle between u and v and its derivatives.
struct Cosine {
	double value;
	Vector byU, byV;
};
Cosine CosineBetween(const Vector & u, const Vector & v) {
	const double lengthU = Length(u), lengthV = Length(v);
	const Vector unitU = u * (1.0 / lengthU), unitV = v * (1.0 / lengthV);
	const double value = std::clamp(Dot(unitU, unitV), -1.0, 1.0);
	return {value, (unitV - unitU * value) * (1.0 / lengthU),
			(unitU - unitV * value) * (1.0 / lengthV)};
}

struct ValueAndSlope {
	double value, slope;
};

/// 1 - cos(n t) as a function of c = cos t, n being 3 or 4. It falls again below
/// t = 180 / n, down to 0 where two neighbours of the vertex coincide; there a
/// parabola that goes on rising takes its place, with the same value and slope.
ValueAndSlope PeriodicAngle(int n, double c) {
	const double top = n == 3 ? 0.5 : std::sqrt(0.5);
	if (c > top) return {2.0 + 16.0 * (c - top) * (c - top), 32.0 * (c - top)};
	if (n == 3) return {1.0 - (4.0 * c * c * c - 3.0 * c), 3.0 - 12.0 * c * c};
	const double c2 = c * c;
	return {8.0 * c2 - 8.0 * c2 * c2, 16.0 * c - 32.0 * c2 * c};
}

/// cos(n p) as a function of c = cos p, n being 2, 3 or 6.
ValueAndSlope CosineOfMultiple(int n, double c) {
	if (n == 2) return {2.0 * c * c - 1.0, 4.0 * c};
	const double c3 = 4.0 * c * c * c - 3.0 * c, slope3 = 12.0 * c * c - 3.0;
	if (n == 3) return {c3, slope3};
	return {2.0 * c3 * c3 - 1.0, 4.0 * c3 * slope3};
}

/// 0 where a bond angle is linear, 1 from 10 degrees off it, as a function of its cosine.
ValueAndSlope TorsionFade(double cosine) {
	static const double width = 1.0 - std::cos(10.0 * kDegree);
	const double u = (1.0 - std::fabs(cosine)) / width;
	if (u >= 1.0) return {1.0, 0.0};
	const double slope = 30.0 * u * u * (1.0 - u) * (1.0 - u) / width;
	return {u * u * u * (10.0 - 15.0 * u + 6.0 * u * u), cosine > 0.0 ? -slope : slope};
}

bool Trigonal(const UffParameters & type) {
	return type.Geometry() == '2' || type.Geometry() == 'R';
}
bool Tetrahedral(const UffParameters & type) { return type.Geometry() == '3'; }
bool OxygenGroup(const UffParameters & type) {
	return type.element == 8 || type.element == 16 || type.element == 34 || type.element == 52 ||
		   type.element == 84;
}

} // namespace

UniversalForceField::UniversalForceField(const ::Frame & frame)
	: topology_(PerceiveUffTopology(frame)) {
	AddBonds();
	AddAngles();
	AddTorsions();
	AddInversions();
	AddExclusions();
}

/// The sum of the radii, less for a multiple bond and for a difference in electronegativity.
double UniversalForceField::NaturalLength(const UffBond & bond) const {
	const UffParameters & a = *topology_.types[bond.atom1];
	const UffParameters & b = *topology_.types[bond.atom2];
	const double sum = a.radius + b.radius;
	const double byOrder = 0.1332 * sum * std::log(bond.order);
	const double root = std::sqrt(a.electronegativity) - std::sqrt(b.electronegativity);
	// Subtracted, although the paper prints a plus: its own examples need the minus.
	const double byElectronegativity =
		a.radius * b.radius * root * root /
		(a.electronegativity * a.radius + b.electronegativity * b.radius);
	return sum - byOrder - byElectronegativity;
}

void UniversalForceField::AddBonds() {
	for (const UffBond & bond : topology_.bonds) {
		const double length = NaturalLength(bond);
		const double charges =
			topology_.types[bond.atom1]->charge * topology_.types[bond.atom2]->charge;
		bonds_.push_back({{bond.atom1, bond.atom2},
						  length,
						  kChargeConstant * charges / (length * length * length)});
	}
}

void UniversalForceField::AddAngles() {
	for (std::size_t vertex = 0; vertex < topology_.neighbours.size(); vertex++) {
		const std::vector<UffNeighbour> & around = topology_.neighbours[vertex];
		const char geometry = topology_.types[vertex]->Geometry();
		// A type for two bonds, such as that of chlorine, has no angle for more.
		const bool linear = topology_.types[vertex]->angle == 180.0;
		if (around.size() == 5 || around.size() > 6 || (linear && around.size() > 2)) continue;
		if (geometry == '4' && around.size() > 4) continue;
		for (std::size_t i = 0; i < around.size(); i++)
			for (std::size_t j = i + 1; j < around.size(); j++)
				AddAngle(around[i], vertex, around[j]);
	}
}

void UniversalForceField::AddAngle(const UffNeighbour & from, std::size_t vertex,
								   const UffNeighbour & to) {
	const UffParameters & type = *topology_.types[vertex];
	AngleTerm term = {{from.atom, vertex, to.atom}, AngleForm::Bent, 0.0, 0.0, 0.0, 0.0};
	double natural = type.angle;
	if (topology_.neighbours[vertex].size() == 6 || natural == 90.0) {
		term.form = AngleForm::Orthogonal; // SF6 too, whose type is tetrahedral
		natural = 90.0;
	} else if (natural == 180.0) {
		term.form = AngleForm::Linear;
	} else if (natural == 120.0) {
		term.form = AngleForm::Trigonal;
	}

	const double a = NaturalLength(topology_.bonds[from.bond]);
	const double b = NaturalLength(topology_.bonds[to.bond]);
	const double cosine = std::cos(natural * kDegree);
	const double sine2 = 1.0 - cosine * cosine;
	const double c2 = a * a + b * b - 2.0 * a * b * cosine; // the square of the third side
	term.constant = kChargeConstant * topology_.types[from.atom]->charge *
					topology_.types[to.atom]->charge / (c2 * c2 * std::sqrt(c2)) *
					(3.0 * a * b * sine2 - c2 * cosine);
	switch (term.form) {
		case AngleForm::Linear:
			break;
		case AngleForm::Trigonal:
			term.constant /= 9.0;
			break;
		case AngleForm::Orthogonal:
			term.constant /= 16.0;
			break;
		case AngleForm::Bent:
			term.c2 = 1.0 / (4.0 * sine2);
			term.c1 = -4.0 * term.c2 * cosine;
			term.c0 = term.c2 * (2.0 * cosine * cosine + 1.0);
			break;
	}
	angles_.push_back(term);
}

void UniversalForceField::AddTorsions() {
	for (const UffBond & bond : topology_.bonds) AddTorsionsAbout(bond);
}

void UniversalForceField::AddTorsionsAbout(const UffBond & bond) {
	const UffParameters & first = *topology_.types[bond.atom1];
	const UffParameters & second = *topology_.types[bond.atom2];
	const bool bothTetrahedral = Tetrahedral(first) && Tetrahedral(second);
	const bool bothTrigonal = Trigonal(first) && Trigonal(second);
	const bool mixed =
		(Tetrahedral(first) && Trigonal(second)) || (Trigonal(first) && Tetrahedral(second));
	if (!bothTetrahedral && !bothTrigonal && !mixed) return;

	const double sp2Barrier =
		5.0 * std::sqrt(first.sp2Torsion * second.sp2Torsion) * (1.0 + 4.18 * std::log(bond.order));
	int periodicity = 6;
	double barrier = 1.0, sign = 1.0;
	if (bothTetrahedral && OxygenGroup(first) && OxygenGroup(second)) {
		periodicity = 2;
		barrier = std::sqrt((first.element == 8 ? 2.0 : 6.8) * (second.element == 8 ? 2.0 : 6.8));
		sign = -1.0;
	} else if (bothTetrahedral) {
		periodicity = 3;
		barrier = std::sqrt(first.sp3Torsion * second.sp3Torsion);
		sign = -1.0;
	} else if (bothTrigonal) {
		periodicity = 2;
		barrier = sp2Barrier;
	} else if (OxygenGroup(Tetrahedral(first) ? first : second) &&
			   !OxygenGroup(Tetrahedral(first) ? second : first)) {
		periodicity = 2;
		barrier = sp2Barrier;
		sign = -1.0;
	}

	const std::size_t begin = torsions_.size();
	for (const UffNeighbour & a : topology_.neighbours[bond.atom1])
		for (const UffNeighbour & d : topology_.neighbours[bond.atom2]) {
			if (a.atom == bond.atom2 || d.atom == bond.atom1 || a.atom == d.atom) continue;
			TorsionTerm term = {
				{a.atom, bond.atom1, bond.atom2, d.atom}, periodicity, 0.5 * barrier, sign};
			// An sp3 atom next to a double bond, as in propene, eclipses that bond.
			const std::size_t end = Trigonal(first) ? a.atom : d.atom;
			if (mixed && periodicity == 6 && Trigonal(*topology_.types[end])) {
				term.periodicity = 3;
				term.constant = 1.0;
				term.sign = -1.0;
			}
			torsions_.push_back(term);
		}
	const double share = static_cast<double>(torsions_.size() - begin);
	for (std::size_t i = begin; i < torsions_.size(); i++) torsions_[i].constant /= share;
	if (barrier <= 0.0) torsions_.resize(begin);
}

void UniversalForceField::AddInversions() {
	for (std::size_t centre = 0; centre < topology_.neighbours.size(); centre++) {
		const std::vector<UffNeighbour> & around = topology_.neighbours[centre];
		if (around.size() != 3) continue;
		const UffParameters & type = *topology_.types[centre];
		InversionTerm term = {{centre, 0, 0, 0}, 6.0, 1.0, -1.0, 0.0};
		double natural = 0.0; // the angle out of the plane, of the pyramidal elements
		switch (type.element) {
			case 6:
			case 7:
			case 8:
				if (!Trigonal(type)) continue;
				for (const UffNeighbour & neighbour : around)
					if (type.element == 6 && topology_.types[neighbour.atom]->label == "O_2")
						term.constant = 50.0;
				break;
			case 15:
				natural = 84.4339;
				break;
			case 33:
				natural = 86.9735;
				break;
			case 51:
				natural = 87.7047;
				break;
			case 83:
				natural = 90.0;
				break;
			default:
				continue;
		}
		if (natural > 0.0) {
			// The least at the natural angle, and 22 kcal/mol more when planar
			const double cosine = std::cos(natural * kDegree);
			term.c1 = -4.0 * cosine;
			term.c2 = 1.0;
			term.c0 = 2.0 * cosine * cosine + 1.0;
			term.constant = 22.0 / (term.c0 + term.c1 + term.c2);
		}
		term.constant /= 3.0; // the mean over which neighbour is the one out of the plane
		for (std::size_t out = 0; out < 3; out++) {
			term.atoms[1] = around[(out + 1) % 3].atom;
			term.atoms[2] = around[(out + 2) % 3].atom;
			term.atoms[3] = around[out].atom;
			inversions_.push_back(term);
		}
	}
}

/// Bonded atoms, and the two ends of each angle.
void UniversalForceField::AddExclusions() {
	excluded_.resize(topology_.types.size());
	const auto exclude = [this](std::size_t a, std::size_t b) {
		excluded_[std::min(a, b)].push_back(std::max(a, b));
	};
	for (const BondTerm & term : bonds_) exclude(term.atoms[0], term.atoms[1]);
	for (const AngleTerm & term : angles_) exclude(term.atoms[0], term.atoms[2]);
	for (std::vector<std::size_t> & atoms : excluded_) {
		std::sort(atoms.begin(), atoms.end());
		atoms.erase(std::unique(atoms.begin(), atoms.end()), atoms.end());
	}
}

double UniversalForceField::BondEnergy(const std::vector<double> & x,
									   std::vector<double> & gradient) const {
	double energy = 0.0;
	for (const BondTerm & term : bonds_) {
		const Vector between = Position(x, term.atoms[1]) - Position(x, term.atoms[0]);
		const double length = Length(between), stretch = length - term.length;
		energy += 0.5 * term.constant * stretch * stretch;
		// Atoms in the same place are pushed apart in some direction.
		const Vector unit = length > kShortest ? between * (1.0 / length) : Vector(1.0, 0.0, 0.0);
		const Vector force = unit * (term.constant * stretch);
		Add(gradient, term.atoms[1], force);
		Add(gradient, term.atoms[0], force * -1.0);
	}
	return energy;
}

double UniversalForceField::AngleEnergy(const std::vector<double> & x,
										std::vector<double> & gradient) const {
	double energy = 0.0;
	for (const AngleTerm & term : angles_) {
		const Vector vertex = Position(x, term.atoms[1]);
		const Vector u = Position(x, term.atoms[0]) - vertex;
		const Vector v = Position(x, term.atoms[2]) - vertex;
		if (Length(u) < kShortest || Length(v) < kShortest) continue;
		const Cosine cosine = CosineBetween(u, v);
		const double c = cosine.value;
		ValueAndSlope form = {0.0, 0.0};
		switch (term.form) {
			case AngleForm::Linear:
				form = {1.0 + c, 1.0};
				break;
			case AngleForm::Trigonal:
				form = PeriodicAngle(3, c);
				break;
			case AngleForm::Orthogonal:
				form = PeriodicAngle(4, c);
				break;
			case AngleForm::Bent:
				form = {term.c0 + term.c1 * c + term.c2 * (2.0 * c * c - 1.0),
						term.c1 + 4.0 * term.c2 * c};
				break;
		}
		energy += term.constant * form.value;
		const Vector byU = cosine.byU * (term.constant * form.slope);
		const Vector byV = cosine.byV * (term.constant * form.slope);
		Add(gradient, term.atoms[0], byU);
		Add(gradient, term.atoms[2], byV);
		Add(gradient, term.atoms[1], (byU + byV) * -1.0);
	}
	return energy;
}

double UniversalForceField::TorsionEnergy(const std::vector<double> & x,
										  std::vector<double> & gradient) const {
	double energy = 0.0;
	for (const TorsionTerm & term : torsions_) {
		// The bonds a-b, b-c and c-d
		const Vector p = Position(x, term.atoms[1]) - Position(x, term.atoms[0]);
		const Vector q = Position(x, term.atoms[2]) - Position(x, term.atoms[1]);
		const Vector r = Position(x, term.atoms[3]) - Position(x, term.atoms[2]);
		if (Length(p) < kShortest || Length(q) < kShortest || Length(r) < kShortest) continue;
		const Cosine angle1 = CosineBetween(p, q), angle2 = CosineBetween(q, r);
		const ValueAndSlope fade1 = TorsionFade(angle1.value), fade2 = TorsionFade(angle2.value);
		if (fade1.value * fade2.value <= 0.0) continue;

		const Vector m = Cross(p, q), n = Cross(q, r);
		const Cosine dihedral = CosineBetween(m, n);
		const ValueAndSlope multiple = CosineOfMultiple(term.periodicity, dihedral.value);
		const double unfaded = term.constant * (1.0 - term.sign * multiple.value);
		energy += fade1.value * fade2.value * unfaded;

		// The derivatives by p, q and r: of the dihedral angle, then of the two fades
		const double byDihedral =
			-fade1.value * fade2.value * term.constant * term.sign * multiple.slope;
		const double byAngle1 = unfaded * fade1.slope * fade2.value;
		const double byAngle2 = unfaded * fade1.value * fade2.slope;
		const Vector byP = Cross(q, dihedral.byU) * byDihedral + angle1.byU * byAngle1;
		const Vector byQ = (Cross(dihedral.byU, p) + Cross(r, dihedral.byV)) * byDihedral +
						   angle1.byV * byAngle1 + angle2.byU * byAngle2;
		const Vector byR = Cross(dihedral.byV, q) * byDihedral + angle2.byV * byAngle2;
		Add(gradient, term.atoms[0], byP * -1.0);
		Add(gradient, term.atoms[1], byP - byQ);
		Add(gradient, term.atoms[2], byQ - byR);
		Add(gradient, term.atoms[3], byR);
	}
	return energy;
}

double UniversalForceField::InversionEnergy(const std::vector<double> & x,
											std::vector<double> & gradient) const {
	double energy = 0.0;
	for (const InversionTerm & term : inversions_) {
		const Vector centre = Position(x, term.atoms[0]);
		const Vector u = Position(x, term.atoms[1]) - centre;
		const Vector v = Position(x, term.atoms[2]) - centre;
		const Vector w = Position(x, term.atoms[3]) - centre;
		const Vector normal = Cross(u, v);
		// No plane without two directions
		if (Length(w) < kShortest || Length(normal) < kShortest) continue;
		const Cosine sine = CosineBetween(normal, w);
		const double s = sine.value;
		// With w along the normal the energy has a cusp, and so no gradient.
		const double c = std::sqrt(std::max(1.0 - s * s, 0.0));
		energy += term.constant * (term.c0 + term.c1 * c + term.c2 * (1.0 - 2.0 * s * s));
		const double byCosine = c > kShortest ? -term.c1 * s / c : 0.0;
		const double slope = term.constant * (byCosine - 4.0 * term.c2 * s);
		const Vector byU = Cross(v, sine.byU) * slope;
		const Vector byV = Cross(sine.byU, u) * slope;
		const Vector byW = sine.byV * slope;
		Add(gradient, term.atoms[1], byU);
		Add(gradient, term.atoms[2], byV);
		Add(gradient, term.atoms[3], byW);
		Add(gradient, term.atoms[0], (byU + byV + byW) * -1.0);
	}
	return energy;
}

double UniversalForceField::VanDerWaalsEnergy(const std::vector<double> & x,
											  std::vector<double> & gradient) const {
	double energy = 0.0;
	const std::size_t count = topology_.types.size();
	for (std::size_t i = 0; i < count; i++) {
		const UffParameters & a = *topology_.types[i];
		const Vector from = Position(x, i);
		auto excluded = excluded_[i].begin();
		for (std::size_t j = i + 1; j < count; j++) {
			if (excluded != excluded_[i].end() && *excluded == j) {
				++excluded;
				continue;
			}
			const UffParameters & b = *topology_.types[j];
			const double depth = std::sqrt(a.vdwDepth * b.vdwDepth);
			const double natural = std::sqrt(a.vdwDistance * b.vdwDistance);
			const Vector between = Position(x, j) - from;
			const double distance = Length(between);
			// Below half the natural distance, the tangent there
			const double core = 0.5 * natural, r = std::max(distance, core);
			const double ratio = natural / r, ratio2 = ratio * ratio;
			const double ratio6 = ratio2 * ratio2 * ratio2;
			const double slope = 12.0 * depth * (ratio6 - ratio6 * ratio6) / r;
			energy += depth * (ratio6 * ratio6 - 2.0 * ratio6) + slope * (distance - r);
			const Vector unit =
				distance > kShortest ? between * (1.0 / distance) : Vector(1.0, 0.0, 0.0);
			Add(gradient, j, unit * slope);
			Add(gradient, i, unit * -slope);
		}
	}
	return energy;
}

UniversalForceField::Evaluation
UniversalForceField::Evaluate(const std::vector<double> & coordinates) const {
	if (coordinates.size() != 3 * topology_.types.size())
		throw std::invalid_argument("UniversalForceField: three coordinates per atom are needed");
	Evaluation result;
	result.gradient.assign(coordinates.size(), 0.0);
	result.energy.bond = BondEnergy(coordinates, result.gradient);
	result.energy.angle = AngleEnergy(coordinates, result.gradient);
	result.energy.torsion = TorsionEnergy(coordinates, result.gradient);
	result.energy.inversion = InversionEnergy(coordinates, result.gradient);
	result.energy.vanDerWaals = VanDerWaalsEnergy(coordinates, result.gradient);
	return result;
}

} // namespace mmp
