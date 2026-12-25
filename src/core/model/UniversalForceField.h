/*
 * The Universal Force Field (UFF): the energy of a molecule and its gradient
 * from nothing but elements, positions and bonds. Made for tidying up a drawn
 * structure; its energies are no substitute for a calculation, and there is no
 * electrostatic term.
 */

#ifndef MMP_UNIVERSALFORCEFIELD_H
#define MMP_UNIVERSALFORCEFIELD_H

#include "UffTyping.h"

#include <cstddef>
#include <vector>

class Frame;

namespace mmp {

/**
 * A. K. Rappe et al., J. Am. Chem. Soc. 114, 10024 (1992), with these changes,
 * all of which matter only far from a sensible structure or where the paper
 * leaves a choice:
 *  - the barrier about a bond is shared by the torsions about it;
 *  - torsions fade out where a bond angle comes within 10 degrees of linear,
 *    since the dihedral angle is undefined there;
 *  - two neighbours of a trigonal, square or octahedral atom cannot fall on
 *    top of each other, which the paper's cosine would let them do;
 *  - the van der Waals repulsion is linear below half the natural distance;
 *  - the neighbours of an atom with five, or more than six, bonds repel each
 *    other instead of having natural angles.
 *
 * The atom types and bond orders are those of the structure the object was
 * made from, wherever the atoms are later. Immutable, so one object can be
 * used from several threads.
 */
class UniversalForceField {
public:
	/// kcal/mol
	struct Energy {
		double bond = 0.0;
		double angle = 0.0;
		double torsion = 0.0;
		double inversion = 0.0;
		double vanDerWaals = 0.0;

		double Total() const { return bond + angle + torsion + inversion + vanDerWaals; }
	};
	struct Evaluation {
		Energy energy;
		std::vector<double> gradient; ///< kcal/mol/Angstrom, laid out as the coordinates
	};

	/// Keeps nothing of the frame, whose coordinates must be in Angstrom.
	/// @throws mmp::Error as PerceiveUffTopology.
	explicit UniversalForceField(const ::Frame & frame);

	const UffTopology & Topology() const { return topology_; }

	/**
	 * The work grows with the square of the number of atoms: there is no cutoff.
	 *
	 * @param coordinates x, y and z of each atom, Angstrom.
	 * @throws std::invalid_argument if there are not three per atom.
	 */
	Evaluation Evaluate(const std::vector<double> & coordinates) const;

private:
	enum class AngleForm {
		Linear,     ///< K (1 + cos t)
		Trigonal,   ///< K (1 - cos 3t)
		Orthogonal, ///< K (1 - cos 4t): square planar and octahedral
		Bent        ///< K (c0 + c1 cos t + c2 cos 2t)
	};
	struct BondTerm {
		std::size_t atoms[2];
		double length, constant;
	};
	struct AngleTerm {
		std::size_t atoms[3]; ///< the vertex is the second
		AngleForm form;
		double constant, c0, c1, c2;
	};
	struct TorsionTerm {
		std::size_t atoms[4];
		int periodicity; ///< 2, 3 or 6
		double constant; ///< half the barrier
		double sign;     ///< the cosine of periodicity times the natural angle
	};
	struct InversionTerm {
		std::size_t atoms[4]; ///< the centre, two atoms of the plane and the one out of it
		double constant, c0, c1, c2;
	};

	void AddBonds();
	void AddAngles();
	void AddAngle(const UffNeighbour & from, std::size_t vertex, const UffNeighbour & to);
	void AddTorsions();
	void AddTorsionsAbout(const UffBond & bond);
	void AddInversions();
	void AddExclusions();

	double NaturalLength(const UffBond & bond) const;

	double BondEnergy(const std::vector<double> & x, std::vector<double> & gradient) const;
	double AngleEnergy(const std::vector<double> & x, std::vector<double> & gradient) const;
	double TorsionEnergy(const std::vector<double> & x, std::vector<double> & gradient) const;
	double InversionEnergy(const std::vector<double> & x, std::vector<double> & gradient) const;
	double VanDerWaalsEnergy(const std::vector<double> & x, std::vector<double> & gradient) const;

	UffTopology topology_;
	std::vector<BondTerm> bonds_;
	std::vector<AngleTerm> angles_;
	std::vector<TorsionTerm> torsions_;
	std::vector<InversionTerm> inversions_;
	/// Per atom, the higher numbered atoms without a van der Waals term, ascending.
	std::vector<std::vector<std::size_t>> excluded_;
};

} // namespace mmp

#endif
