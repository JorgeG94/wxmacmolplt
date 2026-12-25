/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Frame.cpp

	Class to organize data which is specific to one geometry point

	BMB 4/1998
	Added Bond Order and Hydrogen Bond generation 12/1998
	Fixed problem reading incomplete sets of UHF orbitals in ParseEigenVectors - 10/2000 BMB
	Moved normal mode parsing to ParseNormalModes - 1/2001 BMB
	Updated CI orbital parser for addition of sym - 8/2002 BMB
	Adjusted the MP2 orbital dat file parser for reduced variational space - 9/2002 BMB
*/

#include "Globals.h"
#include "GlobalExceptions.h"
#include "MyTypes.h"
#include "myFiles.h"
#include "Frame.h"
#include "Progress.h"
#include "Prefs.h"
#include "Gradient.h"
#include "AtomTypeList.h"
#include <string.h>
#include <new>
#include <algorithm>
#include <cmath>
#include <ctype.h>
#include "MoleculeOwner.h"

#if defined(WIN32)
#undef AddAtom
#endif


Frame::Frame(MoleculeOwner * myMolWin) {
	MolWin = myMolWin;
	Energy = 0.0;
	time = 0.0;
	IRCPt = 0;

	natoms_selected = 0;
	targeted_atom = -1;
}

Frame::~Frame(void) = default;
void Frame::DeleteOrbitals(void) { Orbs.clear(); }

mpAtom * Frame::InsertAtom(const mpAtom & atom, long index) {
	const long count = GetNumAtoms();
	mpAtom * result;
	if ((index<=-1)||(index>=count)) {	//Add to the end of the list
		Atoms.push_back(atom);
		if (!SpecialAtoms.empty()) SpecialAtoms.push_back(CPoint3D());
		result = &Atoms.back();
	} else {	//insert the atom into the middle of the list
		result = &*Atoms.insert(Atoms.begin() + index, atom);
		if (index < static_cast<long>(SpecialAtoms.size())) SpecialAtoms.insert(SpecialAtoms.begin() + index, CPoint3D());

		Fragments.InsertAtom(index);
		// Adjust bonds that connect higher-numbered atoms.
		for (Bond & bond : Bonds) {
			if (bond.Atom1 >= index) bond.Atom1++;
			if (bond.Atom2 >= index) bond.Atom2++;
		}

		if (targeted_atom >= index) {
			targeted_atom++;
		}
	}
	//Delete any orbitals and normal modes
	Vibs.reset();
	DeleteOrbitals();
	Surfaces.clear();
	DiscardSpectrumData();
	return result;
}

bool Frame::SetSpectrumData(mmp::SpectrumData data) {
	if (!data.FitsAtoms(Atoms.size())) return false;
	Spectra = std::move(data);
	return true;
}

bool Frame::SetFragmentation(mmp::Fragmentation fragmentation) {
	if (!fragmentation.FitsAtoms(Atoms.size())) return false;
	Fragments = std::move(fragmentation);
	return true;
}

void Frame::RestoreAtomsAndBonds(const std::vector<mpAtom> & atoms, const std::vector<Bond> & bonds,
								 const std::vector<CPoint3D> & specialAtoms,
								 const mmp::Fragmentation & fragmentation) {
	const bool sameElements =
		std::equal(Atoms.begin(), Atoms.end(), atoms.begin(), atoms.end(),
				   [](const mpAtom & a, const mpAtom & b) { return a.GetType() == b.GetType(); });
	if (!sameElements) DiscardSpectrumData();
	Atoms = atoms;
	Bonds = bonds;
	SpecialAtoms = specialAtoms;
	Fragments = fragmentation;
}

mpAtom *Frame::AddAtom(int AtomType, const CPoint3D & AtomPosition,
					   long index) {

	/* AtomType is the atom's atomic number, starting with hydrogen at 1. It is used to index the
	   atom types array elsewhere so must be validated. */

	mpAtom atom;
	if ((AtomType>0)&&(AtomType<=kMaxAtomTypes))
		atom.Type = AtomType;
	else
		atom.Type = 114; //Convert invalid types to a max type to clearly indicate a problem
	atom.Position = AtomPosition;
	atom.flags = 0;
	atom.SetDefaultCoordinationNumber();
	atom.SetDefaultLonePairCount();
	return InsertAtom(atom, index);
}

mpAtom * Frame::AddAtom(const mpAtom& atm, long index, const CPoint3D *pos) {
	//Copy first: atm and pos may point into Atoms, which the insertion can move
	mpAtom atom(atm);
	if (pos) {
		atom.Position = *pos;
	}
	if (atom.GetSelectState()) {
		natoms_selected++;
	}
	return InsertAtom(atom, index);
}

void Frame::ReadGradient(BufferFile * Buffer, FileOffset SearchLength) {
	FileOffset SavedPos = Buffer->GetFilePos(), npos;
	bool	found=false;
	int		Style = 1;

	if (Buffer->LocateKeyWord(" NSERCH", 7, SearchLength)) {	//Search for gradient data at the end of an optimization point
		found = true;
	} else if (Buffer->LocateKeyWord("UNITS ARE HARTREE/BOHR    E'X", 29, SearchLength)) {
		Buffer->BackupnLines(6);
		Style = 2;
		found = true;
	} else if (Buffer->LocateKeyWord("ATOM                 E'X", 24, SearchLength)) {
		//GAMESS 2006 prints the same table without the units line
		Buffer->BackupnLines(6);
		Style = 2;
		found = true;
	}
	if (found) {
		Gradient = std::make_unique<GradientData>();
		npos = Buffer->GetFilePos();
		if (Buffer->LocateKeyWord("COORDINATES (BOHR)                         GRADIENT (HARTREE/BOHR)",
				60, SearchLength)) {
			Style=0;
			Buffer->SetFilePos(npos);
		}
		if (!Gradient->ParseGAMESSGradient(Buffer, GetNumAtoms(), SearchLength, Style)) {
			Gradient.reset();
		}
	}

	Buffer->SetFilePos(SavedPos);	//reset position so other code isn't broken
}
bool Frame::GradientVectorAvailable(void) const {
	bool result = false;
	if (Gradient) {
		result = Gradient->GradientVectorAvailable(GetNumAtoms());
	}
	return result;
}
bool Frame::RetrieveAtomGradient(long theAtom, CPoint3D & gradVector) const {
	if (Gradient) return Gradient->RetrieveAtomGradient(theAtom, gradVector);
	return false;
}

float Frame::GetRMSGradient(void) const {
	float result=-1.0f;
	if (Gradient) {
		result = Gradient->GetRMS();
	}
	return result;
}
float Frame::GetMaxGradient(void) const {
	float result=-1.0;
	if (Gradient) {
		result = Gradient->GetMaximum();
	}
	return result;
}
bool Frame::HasRMSGradient(void) const {
	return Gradient && Gradient->HasRMS();
}
bool Frame::HasMaxGradient(void) const {
	return Gradient && Gradient->HasMaximum();
}
void Frame::SetRMSGradient(float v) {
	if (!Gradient) Gradient = std::make_unique<GradientData>();
	Gradient->SetRMS(v);
}
void Frame::SetMaximumGradient(float v) {
	if (!Gradient) Gradient = std::make_unique<GradientData>();
	Gradient->SetMaximum(v);
}
bool Frame::AddSpecialAtom(CPoint3D Vector, long AtomNum) {
	if ((AtomNum < 0)||(AtomNum >= GetNumAtoms())) return false;
	// Once there is one special atom the vector covers every atom (InsertAtom and DeleteAtom keep it so)
	if (SpecialAtoms.size() < Atoms.size()) SpecialAtoms.resize(Atoms.size());
	SpecialAtoms[AtomNum] = Vector;
	return true;
}
bool Frame::AddBond(long Atom1, long Atom2, const BondOrder & b) {
	bool result = false;
		//Validate the pair of atom references
	if ((Atom1>=0)&&(Atom2>=0)&&(Atom1!=Atom2)&&(Atom1<GetNumAtoms())&&(Atom2<GetNumAtoms())) {
		Bond bond;
			//To improve scanning speed always place the higher atom # first
		bond.Atom1 = (Atom1 > Atom2) ? Atom1 : Atom2;
		bond.Atom2 = (Atom1 > Atom2) ? Atom2 : Atom1;
		bond.Order = b;
		bond.Highlite = 0;
		Bonds.push_back(bond);
		result = true;
	}
	return result;
}

std::vector<int> Frame::ExtraValences(const std::vector<Bond> & bonds) const {
	//One for a double bond, two for a triple, and one in total for any number of aromatic bonds
	std::vector<int> extra(Atoms.size(), 0);
	std::vector<bool> aromatic(Atoms.size(), false);
	for (const Bond & bond : bonds) {
		for (long atom : {bond.Atom1, bond.Atom2}) {
			if ((atom < 0) || (atom >= GetNumAtoms())) continue;
			if (bond.Order == BondOrder::kDoubleBond) {
				extra[atom] += 1;
			} else if (bond.Order == BondOrder::kTripleBond) {
				extra[atom] += 2;
			} else if ((bond.Order == BondOrder::kAromaticBond) && !aromatic[atom]) {
				extra[atom] += 1;
				aromatic[atom] = true;
			}
		}
	}
	return extra;
}

void Frame::FollowBondOrders(long iatom, int before, int after) {
	//Only a change counts, so a number chosen by the user, a prototype or a file otherwise survives
	if ((before == after) || (iatom < 0) || (iatom >= GetNumAtoms())) return;
	mpAtom & atom = Atoms[iatom];
	const short z = atom.GetType();
	const bool pBlock = ((z >= 5) && (z <= 9)) || ((z >= 13) && (z <= 17)) ||
						((z >= 31) && (z <= 35)) || ((z >= 49) && (z <= 53)) ||
						((z >= 81) && (z <= 85));
	if (!pBlock) return;
	const int element = atom.DefaultCoordinationNumber();
	int coordination = atom.GetCoordinationNumber();
	if (coordination <= element)
		coordination = element - after;
	else
		coordination -= after - before; //raised by the user: keep the difference
	atom.SetCoordinationNumber(static_cast<short>(std::max(coordination, 0)));
}

void Frame::SetBondOrder(long BondNum, BondOrder NewOrder) {
	if ((BondNum < 0) || (BondNum >= GetNumBonds())) return;
	Bond & bond = Bonds[BondNum];
	//Readers set orders bond by bond; don't count valences when nothing can change
	const auto multiple = [](BondOrder o) {
		return (o == BondOrder::kDoubleBond) || (o == BondOrder::kTripleBond) ||
			   (o == BondOrder::kAromaticBond);
	};
	if ((bond.Order == NewOrder) || (!multiple(bond.Order) && !multiple(NewOrder))) {
		bond.Order = NewOrder;
		return;
	}
	const std::vector<int> before = ExtraValences(Bonds);
	bond.Order = NewOrder;
	const std::vector<int> after = ExtraValences(Bonds);
	for (long atom : {bond.Atom1, bond.Atom2}) FollowBondOrders(atom, before[atom], after[atom]);
}

namespace {

/// Whether atoms of elements iType and jType, the square root of distance2 apart, are
/// automatically bonded, and if so the order of that bond.
bool GuessBond(const WinPrefs & prefs, int iType, int jType, float distance2, BondOrder & order) {
	float maxLength = prefs.GetMaxBondLength();
	maxLength *= maxLength;
	if (distance2 <= maxLength) {
		order = BondOrder::kSingleBond;
		return true;
	}
	if (!prefs.GetAutoBond()) return false;
	float autoDist = prefs.GetAutoBondScale() *
					 ((float)(prefs.GetAtomSize(iType - 1) + prefs.GetAtomSize(jType - 1)));
	autoDist *= autoDist;
	if (!(distance2 <= autoDist)) return false;
	order = BondOrder::kSingleBond;
	//See if this might qualify as a multiple bond
	if (prefs.DetermineBondOrder() && (iType != 1) && (jType != 1)) {
		if (distance2 <= (.725 * .725 * autoDist))
			order = BondOrder::kTripleBond;
		else if (distance2 <= (0.80 * 0.80 * autoDist))
			order = BondOrder::kDoubleBond;
	}
	return true;
}

} // namespace

bool Frame::SetBondLength(long ibond, float length, const WinPrefs & prefs) {
	if ((ibond < 0) || (ibond >= GetNumBonds())) return false;
	if (!std::isfinite(length) || !(length > 0.0f)) return false;
	const long atom1 = Bonds[ibond].Atom1, atom2 = Bonds[ibond].Atom2;
	const long count = GetNumAtoms();
	if ((atom1 < 0) || (atom1 >= count) || (atom2 < 0) || (atom2 >= count)) return false;
	CPoint3D axis = Atoms[atom1].Position - Atoms[atom2].Position; //towards atom1
	const float oldLength = axis.Magnitude();
	if (!(oldLength > 0.0f)) return false;

	//Who is bonded to whom, leaving out hydrogen bonds and the bond being set
	std::vector<std::vector<long>> neighbours(count);
	for (const Bond & bond : Bonds) {
		const long a = bond.Atom1, b = bond.Atom2;
		if ((bond.Order == BondOrder::kHydrogenBond) || (a < 0) || (a >= count) || (b < 0) ||
			(b >= count))
			continue;
		if (((a == atom1) && (b == atom2)) || ((a == atom2) && (b == atom1))) continue;
		neighbours[a].push_back(b);
		neighbours[b].push_back(a);
	}
	//The atoms reached from start
	auto side = [&](long start) {
		std::vector<bool> reached(count, false);
		std::vector<long> atoms(1, start);
		reached[start] = true;
		for (size_t next = 0; next < atoms.size(); next++) {
			for (long atom : neighbours[atoms[next]]) {
				if (!reached[atom]) {
					reached[atom] = true;
					atoms.push_back(atom);
				}
			}
		}
		return atoms;
	};
	std::vector<long> moving = side(atom1);
	bool moveAtom1 = true;
	if (std::find(moving.begin(), moving.end(), atom2) != moving.end()) {
		//A ring, which has no sides
		moveAtom1 = neighbours[atom1].size() <= neighbours[atom2].size();
		moving.assign(1, moveAtom1 ? atom1 : atom2);
	} else {
		std::vector<long> other = side(atom2);
		if (other.size() < moving.size()) {
			moving.swap(other);
			moveAtom1 = false;
		}
	}
	float shift = (length - oldLength) / oldLength;
	if (!moveAtom1) shift = -shift;
	const CPoint3D offset = axis * shift;
	for (long atom : moving) Atoms[atom].Position += offset;

	const BondOrder order = Bonds[ibond].Order;
	const int iType = Atoms[atom1].GetType(), jType = Atoms[atom2].GetType();
	if (((order == BondOrder::kSingleBond) || (order == BondOrder::kDoubleBond) ||
		 (order == BondOrder::kTripleBond)) &&
		prefs.GetAutoBond() && prefs.DetermineBondOrder() && (iType <= 115) && (jType <= 115)) {
		const CPoint3D apart = Atoms[atom1].Position - Atoms[atom2].Position;
		BondOrder guess = BondOrder::kSingleBond; //the bond stays when it is too long for one
		GuessBond(prefs, iType, jType, apart.x * apart.x + apart.y * apart.y + apart.z * apart.z,
				  guess);
		SetBondOrder(ibond, guess);
	}
	return true;
}

bool Frame::GetBondLength(long atom1, long atom2, float * length) {

	bool result = false;

	if ((atom1 >= 0)&&(atom2>=0)&&(atom1<GetNumAtoms())&&(atom2<GetNumAtoms())&&(atom1!=atom2)) {
		CPoint3D offset;
		offset.x = Atoms[atom1].Position.x - Atoms[atom2].Position.x;
		offset.y = Atoms[atom1].Position.y - Atoms[atom2].Position.y;
		offset.z = Atoms[atom1].Position.z - Atoms[atom2].Position.z;
		*length = offset.Magnitude();
		result = true;
	}

	return result;
}
bool Frame::GetBondAngle(long atom1, long atom2, long atom3, float * result) {
	bool res = false;

	if ((atom1 >= 0)&&(atom2>=0)&&(atom3>=0)&&(atom1<GetNumAtoms())&&(atom2<GetNumAtoms())&&
		(atom3<GetNumAtoms())&&(atom1!=atom2)&&(atom1!=atom3)&&(atom2!=atom3)) {

		CPoint3D offset;
		float	length1, length2, length3;
		offset.x = Atoms[atom2].Position.x - Atoms[atom1].Position.x;
		offset.y = Atoms[atom2].Position.y - Atoms[atom1].Position.y;
		offset.z = Atoms[atom2].Position.z - Atoms[atom1].Position.z;
		length1 = offset.Magnitude();
		offset.x = Atoms[atom1].Position.x - Atoms[atom3].Position.x;
		offset.y = Atoms[atom1].Position.y - Atoms[atom3].Position.y;
		offset.z = Atoms[atom1].Position.z - Atoms[atom3].Position.z;
		length3 = offset.Magnitude();
		offset.x = Atoms[atom3].Position.x - Atoms[atom2].Position.x;
		offset.y = Atoms[atom3].Position.y - Atoms[atom2].Position.y;
		offset.z = Atoms[atom3].Position.z - Atoms[atom2].Position.z;
		length2 = offset.Magnitude();
		if ((fabs(length1)>0.0001)&&(fabs(length3)>0.0001)&&(fabs(length2)>0.0001)) {
			*result = acos(((length1*length1+length2*length2-length3*length3)/
								(2*length1*length2)));
			*result *= kRadToDegree;
		} else *result = 0.0;
		res = true;
	}
	return res;
}
bool Frame::GetBondDihedral(long atom1, long bondAtom, long AngleAtom, long DihedralAtom,
					 float * angle) {
	bool	result = false;
	
	if ((atom1 >= 0)&&(bondAtom>=0)&&(AngleAtom>=0)&&(DihedralAtom>=0)&&(atom1<GetNumAtoms())&&
		(bondAtom<GetNumAtoms())&&(AngleAtom<GetNumAtoms())&&(DihedralAtom<GetNumAtoms())&&
		(atom1!=bondAtom)&&(atom1!=AngleAtom)&&(atom1!=DihedralAtom)&&
		(bondAtom!=AngleAtom)&&(bondAtom!=DihedralAtom)&&(AngleAtom!=DihedralAtom)) {

		CPoint3D BondVector, offset2, offset3;
		//Bond Length
		BondVector.x = Atoms[bondAtom].Position.x - Atoms[atom1].Position.x;
		BondVector.y = Atoms[bondAtom].Position.y - Atoms[atom1].Position.y;
		BondVector.z = Atoms[bondAtom].Position.z - Atoms[atom1].Position.z;
		//Bond angle
		offset2.x = Atoms[atom1].Position.x - Atoms[AngleAtom].Position.x;
		offset2.y = Atoms[atom1].Position.y - Atoms[AngleAtom].Position.y;
		offset2.z = Atoms[atom1].Position.z - Atoms[AngleAtom].Position.z;
		offset2.x = Atoms[AngleAtom].Position.x - Atoms[bondAtom].Position.x;
		offset2.y = Atoms[AngleAtom].Position.y - Atoms[bondAtom].Position.y;
		offset2.z = Atoms[AngleAtom].Position.z - Atoms[bondAtom].Position.z;
		//Dihedral angle
		offset3.x = Atoms[DihedralAtom].Position.x - Atoms[AngleAtom].Position.x;
		offset3.y = Atoms[DihedralAtom].Position.y - Atoms[AngleAtom].Position.y;
		offset3.z = Atoms[DihedralAtom].Position.z - Atoms[AngleAtom].Position.z;
		//	float length3 = offset3.Magnitude();
		CPoint3D UnitIJ = BondVector;
		CPoint3D UnitJK = offset2;
		CPoint3D UnitKL = offset3;
		Normalize3D(&UnitIJ);
		Normalize3D(&UnitJK);
		Normalize3D(&UnitKL);
		CPoint3D Normal1, Normal2;
		CrossProduct3D(&UnitIJ, &UnitJK, &Normal1);
		CrossProduct3D(&UnitJK, &UnitKL, &Normal2);
		float DotPJ = DotProduct3D(&UnitIJ, &UnitJK);
		float DotPK = DotProduct3D(&UnitJK, &UnitKL);
		DotPJ = 1.0 - DotPJ*DotPJ;
		DotPK = 1.0 - DotPK*DotPK;
		if ((DotPJ > 0.0)||(DotPK > 0.0)) {	//3 of the atom are linear, Bad!
			float SinPJ = sqrt(DotPJ);
			float SinPK = sqrt(DotPK);
			float Dot = DotProduct3D(&Normal1, &Normal2)/(SinPJ*SinPK);
			if (fabs(Dot) <= kCosErrorTolerance) {		//Bad value for a cos
				if (Dot > 0.9999) Dot = 1.0;
				else if (Dot < -0.9999) Dot = -1.0;
				*angle = acos(Dot);
				float Pi = acos(-1.0);
				if (fabs(*angle) < kZeroTolerance) *angle = 0.0;
				else if (fabs((*angle)-Pi) < kZeroTolerance) *angle = Pi;
				float Sense = DotProduct3D(&Normal2, &BondVector);
				if (Sense < 0.0) *angle = -*angle;
				*angle *= 180.0/Pi;
				result = true;
			}
		}
	}
	return result;
}
float Frame::GetBondLength(long ibond) {
	CPoint3D offset;
	long atom1 = Bonds[ibond].Atom1;
	long atom2 = Bonds[ibond].Atom2;

	offset.x = Atoms[atom1].Position.x - Atoms[atom2].Position.x;
	offset.y = Atoms[atom1].Position.y - Atoms[atom2].Position.y;
	offset.z = Atoms[atom1].Position.z - Atoms[atom2].Position.z;

	return offset.Magnitude();
}
void Frame::ChangeBond(long theBond, short whichPart, long theAtom) {
	if ((theBond >= 0)&&(theBond < GetNumBonds())&&(theAtom>=0)&&(theAtom<GetNumAtoms())) {
		const long oldAtom = GetBondAtom(theBond, whichPart);
		if ((oldAtom < 0) || (oldAtom == theAtom)) return;
		const std::vector<int> before = ExtraValences(Bonds);
		if (whichPart == 1) Bonds[theBond].Atom1 = theAtom;
		else
			Bonds[theBond].Atom2 = theAtom;
		const std::vector<int> after = ExtraValences(Bonds);
		for (long atom : {oldAtom, theAtom}) FollowBondOrders(atom, before[atom], after[atom]);
	}
}
long Frame::GetBondAtom(long theBond, short thePart) {
	if ((theBond >= 0)&&(theBond < GetNumBonds())) {
		if (thePart == 1) return Bonds[theBond].Atom1;
		else if (thePart == 2) return Bonds[theBond].Atom2;
	}
	return -1;
}
void Frame::DeleteBond(long BondNum) {
	if ((BondNum >= 0) && (BondNum < GetNumBonds())) {
		const long atom1 = Bonds[BondNum].Atom1, atom2 = Bonds[BondNum].Atom2;
		const std::vector<int> before = ExtraValences(Bonds);
		Bonds.erase(Bonds.begin() + BondNum);
		const std::vector<int> after = ExtraValences(Bonds);
		for (long atom : {atom1, atom2}) FollowBondOrders(atom, before[atom], after[atom]);
	}
}
void Frame::DeleteAtom(long AtomNum) {	//remove the atom and pull down any higher atoms
	if ((AtomNum>=0)&&(AtomNum<GetNumAtoms())) {
		if (GetAtomSelection(AtomNum)) {
			natoms_selected--;
		}
		const std::vector<int> before = ExtraValences(Bonds); //by the old atom numbers
		Atoms.erase(Atoms.begin() + AtomNum);
		Fragments.DeleteAtom(AtomNum);
		if (AtomNum < static_cast<long>(SpecialAtoms.size())) SpecialAtoms.erase(SpecialAtoms.begin() + AtomNum);

		if (targeted_atom == AtomNum) {
			targeted_atom = -1;
		} else if (targeted_atom > AtomNum) {
			targeted_atom--;
		}

		//remove this atom from the bond list
		/* for (long ii=0; ii<GetNumBonds(); ii++) { */
		for (long ii = GetNumBonds() - 1; ii >= 0; ii--) {
			if (Bonds[ii].Atom1 == AtomNum || Bonds[ii].Atom2 == AtomNum) {
				Bonds.erase(Bonds.begin() + ii);
			} else {
				if (Bonds[ii].Atom1 > AtomNum) {
					Bonds[ii].Atom1--;
				}
				if (Bonds[ii].Atom2 > AtomNum) {
					Bonds[ii].Atom2--;
				}
			}
		}
		const std::vector<int> after = ExtraValences(Bonds);
		for (long i = 0; i < GetNumAtoms(); i++)
			FollowBondOrders(i, before[(i < AtomNum) ? i : i + 1], after[i]);

		// Delete any orbitals and normal modes
		Vibs.reset();
		DeleteOrbitals();
		Surfaces.clear();
		DiscardSpectrumData();
	}
}
bool Frame::SetAtomType(long theAtom, short atmType) {
	bool result = false;
	if ((theAtom>=0)&&(theAtom<GetNumAtoms())) {
		const long before = Atoms[theAtom].GetType();
		result = Atoms[theAtom].SetType(atmType);
		if (Atoms[theAtom].GetType() != before) DiscardSpectrumData();
		Atoms[theAtom].SetDefaultCoordinationNumber();
		Atoms[theAtom].SetDefaultLonePairCount();
	}
	return result;
}
short Frame::GetAtomType(long iatom) const {
	short	result=0;
	if ((iatom>=0)&&(iatom<GetNumAtoms())) result = Atoms[iatom].GetType();
	return result;
}
bool Frame::GetAtomPosition(long iatom, CPoint3D & p) const {
	bool	result=false;
	if ((iatom>=0)&&(iatom<GetNumAtoms())) {
		result = true;
		p = Atoms[iatom].Position;
	}
	return result;
}
bool Frame::SetAtomPosition(long theAtom, const CPoint3D & pos) {
	bool result = false;
	
	if ((theAtom>=0)&&(theAtom<GetNumAtoms())) {
		Atoms[theAtom].Position = pos;
		result = true;
	}
	return result;
}

bool Frame::SetAtomSelection(long atom_id, bool select_it) {

	// In order to properly maintain the number of atoms that are selected, all
	// atom selection should be done by calling this function.  Calculating the
	// number of atoms selected on the fly is computationally wasteful and is
	// needed frequently, so we want to keep track of the number here.
	
	// If the atom_id is out of bounds, return false.
	if (atom_id < 0 || atom_id >= GetNumAtoms()) {
		return false;
	}

	// If this atom is wanting to be selected, but it's also a
	// symmetry dependent atom and we're in symmetry edit mode,
	// then we do not let it get selected.
	if (select_it && MolWin && MolWin->InSymmetryEditMode() &&
		!Atoms[atom_id].IsSymmetryUnique()) {
		return false;
	}

	// Otherwise, select or deselect the atom and return true.
	if (select_it != Atoms[atom_id].GetSelectState()) {
		if (select_it) {
			natoms_selected++;
		} else {
			natoms_selected--;
		}
	}
	Atoms[atom_id].SetSelectState(select_it);
	return true;

}

bool Frame::GetAtomSelection(long atom_id) const {
	return atom_id >= 0 && atom_id < GetNumAtoms() &&
		Atoms[atom_id].GetSelectState();
}

long Frame::GetNumAtomsSelected(void) const {
	return natoms_selected;
}

long Frame::GetNumElectrons(void) const {
	long	result=0;
	for (long i=0; i<GetNumAtoms(); i++) result += Atoms[i].Type;
	return result;
};

/**
 * Reevaluates the atom's bonds in this frame.  If KeepOldBonds is true and
 * selectedOnly is true, then all bonds between selected atoms are retained and
 * so are all bonds between unselected atoms; the only bonds that change are
 * those between an unselected atom and a selected one.  If KeepOldBonds is
 * true and selectedOnly is false, all incoming bonds are retained and new ones
 * can be added anywhere.  If KeepOldBonds is false, all incoming bonds are 
 * deleted.  In this case, selectedOnly being true will add new bonds only if
 * they involve at least one selected atom, or if true, they may be added
 * anywhere.
 * @param Prefs Preferences used to determining bonding sensitivity.
 * @param KeepOldBonds Flag indicating which bonds to leave alone.
 * @param ProgressInd A progress window to indicate long operational status
 * @param selectedOnly Flag indicating which atoms' bonds to consider.
*/
void Frame::SetBonds(WinPrefs *Prefs, bool KeepOldBonds, Progress * ProgressInd, bool selectedOnly) {

	long		iatm, jatm, maxbonds;
	CPoint3D	offset;
	float		distance, AutoDist=-1.0;
	bool		newBond=true;

	if (ProgressInd) ProgressInd->ChangeText("Determining bonding...");
	maxbonds = GetNumAtoms()*8;
	//The old bonds stay here, and are put back if the operation is cancelled or fails
	std::vector<Bond> OldBonds(std::move(Bonds));
	Bonds.clear();
	Bonds.reserve(maxbonds);
	if (KeepOldBonds) {
		//Here we copy the old bond array over preserving the existing bonds
		for (const Bond & oldBond : OldBonds) {
			// In selectedOnly mode we only copy bonds that connect atoms
			// in the same selection state.  In this way, we reevaluate bonds
			// between the interface between selected and unselected.
			if (selectedOnly) {
				if (Atoms[oldBond.Atom1].GetSelectState() ==
					Atoms[oldBond.Atom2].GetSelectState()) {
					Bonds.push_back(oldBond);
				}
			} else {
				Bonds.push_back(oldBond);
			}
		}
	}
	float AutoScale = Prefs->GetAutoBondScale();
	bool AutoBond = Prefs->GetAutoBond();
	bool HHBondFlag = Prefs->GetHHBondFlag();
	BondOrder lOrder;
	int iType, jType;
	if (GetNumAtoms() <= 0) {
		//Nothing can be bonded (and 100/0 would be infinite progress), so only the kept bonds remain
		return;
	}
	float workTotal = 100.0f/GetNumAtoms();
	if (AutoBond && Prefs->AllowHydrogenBonds()) workTotal /= 3.0f;
	for (iatm=0; iatm<GetNumAtoms(); iatm++) {
		if (ProgressInd) {
			if (!ProgressInd->UpdateProgress((float) iatm*workTotal)) {
				Bonds = std::move(OldBonds);
				return;
			}
		}
		iType = Atoms[iatm].GetType();
		if (iType > 115) continue;
		CPoint3D iPos = Atoms[iatm].Position;
		bool iSelectState = !Atoms[iatm].GetSelectState();
		for (jatm=iatm+1; jatm<GetNumAtoms(); jatm++) {
			if (selectedOnly && iSelectState && !Atoms[jatm].GetSelectState())
				continue;
			jType = Atoms[jatm].GetType();
			if (HHBondFlag)	/*if both atoms are H's don't allow bonds if HHBondFlag is set*/
				if ((iType == 1)&&(jType == 1)) continue;
			if (jType > 115) continue;
			offset = iPos - Atoms[jatm].Position;
			distance = offset.x * offset.x + offset.y * offset.y + offset.z * offset.z;
			//We'll compare the squares of the distances to avoid the sqrt
	//		distance = offset.Magnitude();
			newBond = GuessBond(*Prefs, iType, jType, distance, lOrder);
			if (newBond) {
				if (KeepOldBonds) {
					if (BondExists(iatm, jatm) >= 0) newBond = false;
				}
				if (newBond) {
					if (Atoms[iatm].IsSIMOMMAtom() != Atoms[jatm].IsSIMOMMAtom())
						continue;	//bonds are not allowed between SIMOMM and ab intio atoms
					if (! AddBond(iatm, jatm, lOrder)) {
						MessageAlert("Insufficient Memory for Set Bond\nLength operation. Old Bonds left untouched.");
						Bonds = std::move(OldBonds);
						return;
					}
				}
			}
		}
	}
	if (AutoBond && Prefs->AllowHydrogenBonds()) {
		//Searching the bond list for existing bonds is killing this algorithm when there are large numbers
		//of atoms. Try creating a vector of the existing bonds to iatm and jatm early then search that short
		//list later.
		//These hold bond indices. OtherAtom turns one back into the atom at its far end.
		std::vector<long> bondsToI, bondsToJ;
		auto collectBonds = [this](long atom, std::vector<long> & list) {
			list.clear();
			for (long i=0; i<GetNumBonds(); i++) {
				if ((Bonds[i].Atom1 == atom)||(Bonds[i].Atom2 == atom)) list.push_back(i);
			}
		};
		auto otherAtom = [this](long bond, long atom) {
			return (Bonds[bond].Atom1 == atom) ? Bonds[bond].Atom2 : Bonds[bond].Atom1;
		};
		//The bond in list between its atom and partner, or -1
		auto bondTo = [&](const std::vector<long> & list, long atom, long partner) {
			for (long b : list) {
				if (otherAtom(b, atom) == partner) return b;
			}
			return -1L;
		};
		for (iatm=0; iatm<GetNumAtoms(); iatm++) {
			if (ProgressInd) {
				if (!ProgressInd->UpdateProgress((float) (2*iatm+GetNumAtoms())*workTotal)) {
					Bonds = std::move(OldBonds);
					return;
				}
			}
			iType = Atoms[iatm].GetType();
			//only consider H bonds with N, O, F, P, S, Cl, Se, and Br
			if (iType != 1) continue;	//Loop over hydrogens
			if (selectedOnly && !Atoms[iatm].GetSelectState()) continue;
			float iSize = AutoScale * ((float) (Prefs->GetAtomSize(iType-1)));
			CPoint3D iPos = Atoms[iatm].Position;
			collectBonds(iatm, bondsToI);
			for (jatm=0; jatm<GetNumAtoms(); jatm++) {
				if (selectedOnly && !Atoms[jatm].GetSelectState()) continue;
				jType = Atoms[jatm].GetType();
				if (!(((jType>=7)&&(jType<=9))||((jType>=15)&&(jType<=17))||
					  (jType==34)||(jType==35))) continue;
				
				//At this point iatm is a Hydrogen and jatm is a N, O, F, P, S, Cl, Se, or Br
				bool ijbond = (bondTo(bondsToI, iatm, jatm) >= 0);
				if (!ijbond) {	//can't be an existing bond
					newBond = false;
					offset = iPos - Atoms[jatm].Position;
					distance = offset.x*offset.x + offset.y*offset.y + offset.z*offset.z;
			//		distance = offset.Magnitude();
	//				AutoDist = AutoScale*((float) (Prefs->GetAtomSize(iType-1) + 
	//											   Prefs->GetAtomSize(jType-1)));
					AutoDist = iSize + AutoScale*((float) (Prefs->GetAtomSize(jType-1)));
					float testDistance = 1.6*1.6*AutoDist*AutoDist;
					if (distance <= testDistance) newBond = true;
					
					if (newBond) {
						collectBonds(jatm, bondsToJ);
						//scan the bond list, prevent h-bonds between any pair of
						//atoms which are bonded to the same atom
						for (long i=0; i<GetNumAtoms(); i++) {
							long ib = bondTo(bondsToI, iatm, i);
							//Don't filter on preexisting hydrogen bonds
							if (ib >= 0)
								if (Bonds[ib].Order == BondOrder::kHydrogenBond) {
									//already a H-bond to this H. This is ok if the H
									//is between the heavy atoms. However, if one distance
									//is much bigger than the other the longer one should
									//be dropped.
									float angle;
									GetBondAngle(i, iatm, jatm, &angle);
									if (angle < 70.0) {
										GetBondLength(i, iatm, &testDistance);
										float angle2;
										GetBondAngle(i, jatm, iatm, &angle2);
										if (angle2 > 95.0) {
											if (distance > (testDistance*testDistance)) {
												newBond = false;
												break;
											} else {	//delete the other bond
												//A hydrogen bond, so no coordination number changes
												Bonds.erase(Bonds.begin() + ib);
												//Bonds after the deleted one moved down
												collectBonds(iatm, bondsToI);
												collectBonds(jatm, bondsToJ);
											}
										}
									}
									ib = -1;
								}
							long jb = bondTo(bondsToJ, jatm, i);
							if (jb >= 0)
								if (Bonds[jb].Order == BondOrder::kHydrogenBond) jb = -1;
							if ((ib>=0) && (jb>=0)) {
								//Both atoms have an existing single (or higher) bond
								//and it thus doesn't make sense for them to have an H bond
								newBond = false;
								break;
							}
							if (!newBond) break;
						}
						if (newBond) {
							if (!AddBond(iatm, jatm, BondOrder::kHydrogenBond)) {
								MessageAlert("Insufficient Memory for Set Bond\nLength operation. Old Bonds left untouched.");
								Bonds = std::move(OldBonds);
								return;
							}
							bondsToI.push_back(GetNumBonds()-1);	//the bond just added
						}
					}
				}
			}
		}
	}
	//Open bonding sites follow the bond orders that differ from the old ones
	const std::vector<int> before = ExtraValences(OldBonds);
	const std::vector<int> after = ExtraValences(Bonds);
	for (iatm = 0; iatm < GetNumAtoms(); iatm++) FollowBondOrders(iatm, before[iatm], after[iatm]);
	//Give back the room reserved for bonds that were not found
	if (Bonds.capacity() > Bonds.size()+50) Bonds.shrink_to_fit();
} /* SetBonds */

double Frame::GetMP2Energy(void) const { return GetEnergy(TypeOfEnergy::PT2Energy); }
double Frame::GetKineticEnergy(void) const { return GetEnergy(TypeOfEnergy::KineticEnergy); }
double Frame::GetEnergy(TypeOfEnergy t) const {
	double result = 0.0;
	std::vector<EnergyValue>::const_iterator it = Energies.begin();
	while (it < Energies.end()) {
		if ((*it).type == t) {
			result = (*it).value;
			break;
		}
		++it;
	}
	
	return result;
}
void Frame::SetEnergy(const double & val, TypeOfEnergy t) {
	bool found = false;
	
	std::vector<EnergyValue>::iterator it = Energies.begin();
	while (it < Energies.end()) {
		if ((*it).type == t) {
			(*it).value = val;
			found = true;
			break;
		}
		++it;
	}
	if (!found) Energies.push_back(EnergyValue(val, t));
}

long Frame::BondExists(long a1, long a2) const {
	long result = -1;
	long higherAtom;
	long lowerAtom;
	if (a1 > a2) {
		higherAtom = a1;
		lowerAtom = a2;
	} else {
		higherAtom = a2;
		lowerAtom = a1;
	}

		//We assume that the atom pair is always listed with the higher atom in the Atom1 spot
	for (long i=0; i<GetNumBonds(); i++) {
		if (Bonds[i].Atom1 == higherAtom) {
			if (Bonds[i].Atom2 == lowerAtom) {
//		if ((Bonds[i].Atom1 == a1 && Bonds[i].Atom2 == a2) ||
//			(Bonds[i].Atom1 == a2 && Bonds[i].Atom2 == a1)) {
				result = i;
				break;
			}
		}
	}
	return result;
}

long Frame::GetNumMMAtoms(void) {
	long result = 0;
	for (int i=0; i<GetNumAtoms(); i++)
		if (Atoms[i].IsSIMOMMAtom()) result++;
	return result;
}
AtomTypeList * Frame::GetAtomTypes(void) {
	AtomTypeList * list = new AtomTypeList;
	if (list) {
		for (long i=0; i<GetNumAtoms(); i++) {
			list->AddAtomType(Atoms[i].Type);
		}
	}
	return list;
}

void Frame::toggleMMAtomVisibility(void) {
	for (long i=0; i<GetNumAtoms(); i++) {
		if (Atoms[i].IsSIMOMMAtom()) 
			Atoms[i].SetInvisibility(true-Atoms[i].GetInvisibility());
	}
}

void Frame::toggleAbInitioVisibility(void) {
	for (long i=0; i<GetNumAtoms(); i++) {
		if (! (Atoms[i].IsSIMOMMAtom())) 
			Atoms[i].SetInvisibility(true-Atoms[i].GetInvisibility());
	}
}

void Frame::toggleEFPVisibility(void) {
	for (long i=0; i<GetNumAtoms(); i++) {
		if (Atoms[i].IsEffectiveFragment()) 
			Atoms[i].SetInvisibility(true-Atoms[i].GetInvisibility());
	}
}

void Frame::resetAllSelectState() {
	
	// Typically, atom selection should be done through SetAtomSelection, but
	// we can simulate the effect here.
	for (long i = 0; i < GetNumAtoms(); i++)
		Atoms[i].SetSelectState(false);
	natoms_selected = 0;

	for (long i = 0; i < GetNumBonds(); i++)
		Bonds[i].SetSelectState(false);
}

long Frame::GetAtomNumBonds(long atom_id) const {

	long num_bonds = 0;

	for (long i = 0; i < GetNumBonds(); i++) {
		if (Bonds[i].Atom1 == atom_id || Bonds[i].Atom2 == atom_id) {
			if (Bonds[i].Order > BondOrder::kHydrogenBond) num_bonds++;
		}
	}

	return num_bonds;

}
