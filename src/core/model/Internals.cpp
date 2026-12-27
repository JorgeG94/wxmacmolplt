/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* Internals.cpp

	Classes to handle internal coordinates

	BMB 4/1998
*/

#include "Globals.h"
#include "GlobalExceptions.h"
#include "Internals.h"
#include "Log.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "Math3D.h"
#include <iostream>
#include <algorithm>
#include <cmath>

namespace {

/// The sine of an angle below which its three atoms count as lying in a line.
const float kLinearSine = 1.0e-3f;

/// A unit vector perpendicular to the unit vector axis: on the side of towards or, if
/// that lies along the axis, of x or y.
CPoint3D PerpendicularTo(const CPoint3D & axis, const CPoint3D & towards) {
	for (const CPoint3D & candidate :
		 {towards, CPoint3D(1.0f, 0.0f, 0.0f), CPoint3D(0.0f, 1.0f, 0.0f)}) {
		CPoint3D result = candidate - axis * DotProduct3D(&candidate, &axis);
		if (result.Magnitude() > 1.0e-3f) {
			Normalize3D(&result);
			return result;
		}
	}
	return CPoint3D(0.0f, 0.0f, 1.0f); // not reached: x and y are not both along axis
}

/// The unit vector along v, or z if v has no length.
CPoint3D DirectionOf(CPoint3D v) {
	if (v.Magnitude() < 1.0e-6f) return CPoint3D(0.0f, 0.0f, 1.0f);
	Normalize3D(&v);
	return v;
}

} // namespace

CPoint3D PlaceByInternals(const CPoint3D & bonded, const CPoint3D & angleAtom,
						  const CPoint3D * dihedralAtom, double length, double angle,
						  double dihedral, const CPoint3D & onSide) {
	const double DegToRad = acos(-1.0) / 180.0;
	const CPoint3D axis = DirectionOf(bonded - angleAtom);
	//inPlane and normal are perpendicular to the axis, along dihedrals of 0 and 90 degrees
	CPoint3D inPlane, normal;
	bool plane = false;
	if (dihedralAtom) {
		const CPoint3D toAngle = DirectionOf(angleAtom - *dihedralAtom);
		CrossProduct3D(&toAngle, &axis, &normal);
		plane = normal.Magnitude() > kLinearSine;
	}
	if (plane) {
		Normalize3D(&normal);
		CrossProduct3D(&normal, &axis, &inPlane);
	} else {
		inPlane = PerpendicularTo(axis, onSide - bonded);
		CrossProduct3D(&axis, &inPlane, &normal);
	}
	const double sine = sin(angle * DegToRad);
	return bonded - axis * static_cast<float>(length * cos(angle * DegToRad)) +
		   inPlane * static_cast<float>(length * sine * cos(dihedral * DegToRad)) +
		   normal * static_cast<float>(length * sine * sin(dihedral * DegToRad));
}

Internals::Internals(void) {
}
Internals::Internals(Internals * copy) {
	if (copy->MOPacStyle)
		MOPacStyle = std::make_unique<MOPacInternals>(copy->MOPacStyle.get());
}
void Internals::CreateMOPacInternals(long Num) {
	if (!MOPacStyle) {
		MOPacStyle = std::make_unique<MOPacInternals>(Num);
	}
}
MOPacInternals::MOPacInternals(long Num) {
	const size_t size = static_cast<size_t>(Num);
	ConnectionAtoms.resize(size);
	Values.resize(size);
	Type.resize(size);
}
MOPacInternals::MOPacInternals(MOPacInternals * copy) {
	const size_t used = static_cast<size_t>(copy->Count);
	ConnectionAtoms.assign(copy->ConnectionAtoms.begin(), copy->ConnectionAtoms.begin() + used);
	Values.assign(copy->Values.begin(), copy->Values.begin() + used);
	Type.assign(copy->Type.begin(), copy->Type.begin() + used);
	Count = copy->Count;
}
void Internals::WriteCoordinatesToFile(BufferFile * File, MoleculeData * MainData, WinPrefs * Prefs) {
	if (!MOPacStyle) {
		CreateMOPacInternals(3*MainData->GetMaximumAtomCount());
		if (MOPacStyle) MOPacStyle->GuessInit(MainData);
	}
	if (MOPacStyle) MOPacStyle->WriteCoordinatesToFile(File, MainData, Prefs);
}
void Internals::WriteMPCZMatCoordinatesToFile(BufferFile * File, MoleculeData * MainData, WinPrefs * Prefs) {
	if (!MOPacStyle) {
		CreateMOPacInternals(3*MainData->GetMaximumAtomCount());
		if (MOPacStyle) MOPacStyle->GuessInit(MainData);
	}
	if (MOPacStyle) MOPacStyle->WriteMPCZMatCoordinatesToFile(File, MainData, Prefs);
}
//Guess the connection atom set, then setup the values
void MOPacInternals::GuessInit(MoleculeData * MainData, long theAtom, bool keepOld) {
	Frame * lFrame = MainData->GetCurrentFramePtr();
	if (3*lFrame->GetNumAtoms() > Capacity()) return;
	if (lFrame->GetNumAtoms() < 2) { //no coordinates, but the atom is counted
		if (theAtom < 0) Count = 3 * lFrame->GetNumAtoms();
		return;
	}
	long StartAtom=1, EndAtom=lFrame->GetNumAtoms();
	//Nothing to do for the first atom
	if (theAtom == 0) return;
	if (theAtom>0) {
		StartAtom=theAtom;
		EndAtom=StartAtom+1;
	}
		// First pair of atoms
		CPoint3D BondVector, testVector;
		long BondedAtom, AngleAtom, DihedralAtom, i;
		float BondLength, SecondLength, ThirdLength, testLength;
	for (long iatom=StartAtom; iatom<EndAtom; iatom++) {
			//Find the closest atom to choose as the bonded atom
		BondedAtom = 0;
		BondVector.x = lFrame->Atoms[iatom].Position.x - lFrame->Atoms[0].Position.x;
		BondVector.y = lFrame->Atoms[iatom].Position.y - lFrame->Atoms[0].Position.y;
		BondVector.z = lFrame->Atoms[iatom].Position.z - lFrame->Atoms[0].Position.z;
		BondLength = BondVector.Magnitude();
		SecondLength = ThirdLength = 1.0E10;
		AngleAtom = DihedralAtom = 0;
		for (i=1; i<iatom; i++) {
			testVector.x = lFrame->Atoms[iatom].Position.x - lFrame->Atoms[i].Position.x;
			testVector.y = lFrame->Atoms[iatom].Position.y - lFrame->Atoms[i].Position.y;
			testVector.z = lFrame->Atoms[iatom].Position.z - lFrame->Atoms[i].Position.z;
			testLength = testVector.Magnitude();
			if (testLength<BondLength) {
				ThirdLength = SecondLength;
				DihedralAtom = AngleAtom;
				SecondLength = BondLength;
				AngleAtom = BondedAtom;
				BondedAtom = i;
				BondLength = testLength;
				BondVector = testVector;
			} else if (testLength<SecondLength) {
				ThirdLength = SecondLength;
				DihedralAtom = AngleAtom;
				SecondLength = testLength;
				AngleAtom = i;
			} else if (testLength<ThirdLength) {
				ThirdLength = testLength;
				DihedralAtom = i;
			}
		}	//the three closest atoms are now known
		/* Originally I simply used the closest 3 atoms as the connection atoms.
			However, this apparently does not work so well for large molecules that 
			fold back on themselves, especially those with hydrogen bonds.
			So instead try using the connection list for the atom defining the bond.
		*/
		if (keepOld) {
			if ((ConnectionAtoms[3*iatom]>=0)&&(ConnectionAtoms[3*iatom]<iatom)) {
				if (AngleAtom == ConnectionAtoms[3*iatom]) AngleAtom = BondedAtom;
				if (DihedralAtom == ConnectionAtoms[3*iatom]) DihedralAtom = BondedAtom;
				BondedAtom = ConnectionAtoms[3*iatom];
			}
		}
		//I ran into an issue in an Oh struture where the three defining atoms are linear.
		//Needless to say this doesn't result in a good definition so test for that here.
		//Get the angle between the three defining atoms, if its 0 or 180 they are linear.
		float angle = 0.0f;
		bool valid = lFrame->GetBondAngle(BondedAtom, AngleAtom, DihedralAtom, &angle);
		if (valid && ((fabs(angle)>179.9)||(fabs(angle)<0.1))) {
			float newLength = 1.0E10;
			//find the closest atom that isn't linear with the other two
			for (i=1; i<iatom; i++) {
				if ((i!=BondedAtom)&&(i!=AngleAtom)&&(i!=DihedralAtom)) {
					testVector.x = lFrame->Atoms[iatom].Position.x - lFrame->Atoms[i].Position.x;
					testVector.y = lFrame->Atoms[iatom].Position.y - lFrame->Atoms[i].Position.y;
					testVector.z = lFrame->Atoms[iatom].Position.z - lFrame->Atoms[i].Position.z;
					testLength = testVector.Magnitude();
					if (testLength < newLength) {
						lFrame->GetBondAngle(BondedAtom, AngleAtom, i, &angle);
						if (!((fabs(angle)>179.9)||(fabs(angle)<0.1))) {
							DihedralAtom = i;
							newLength = testLength;
						}
					}
				}
			}
		}
		ConnectionAtoms[3*iatom] = BondedAtom;
		Values[3*iatom] = BondLength;
		Type[3*iatom] = 0;
		if (iatom >= 2) {
			if (keepOld &&(ConnectionAtoms[3*iatom+1]>=0)&&(ConnectionAtoms[3*iatom+1]<iatom)&&
				(ConnectionAtoms[3*iatom+1]!=BondedAtom)) {
				if (DihedralAtom == ConnectionAtoms[3 * iatom + 1]) DihedralAtom = AngleAtom;
				AngleAtom = ConnectionAtoms[3*iatom+1];
			} else {
					//Bond angle - atom -> BondedAtom -> AngleAtom
				if ((BondedAtom > 0)&&(ConnectionAtoms[3*BondedAtom]!=BondedAtom)&&(lFrame->Atoms[iatom].Type>1)&&
					(lFrame->Atoms[ConnectionAtoms[3*BondedAtom]].Type>1)) {
					ConnectionAtoms[3*iatom+1] = ConnectionAtoms[3*BondedAtom];
					if (DihedralAtom == ConnectionAtoms[3*BondedAtom]) DihedralAtom = AngleAtom;
					AngleAtom = ConnectionAtoms[3*BondedAtom];
				} else
					ConnectionAtoms[3*iatom+1] = AngleAtom;
			}
			Type[3*iatom+1] = 1;
			if (iatom >= 3) {
				if (keepOld &&(ConnectionAtoms[3*iatom+2]>=0)&&(ConnectionAtoms[3*iatom+2]<iatom)&&
					(ConnectionAtoms[3*iatom+2]!=BondedAtom)&&(ConnectionAtoms[3*iatom+2]!=AngleAtom)) {
					if (DihedralAtom == ConnectionAtoms[3*iatom+1]) DihedralAtom = BondedAtom;
					DihedralAtom = ConnectionAtoms[3*iatom+2];
				} else {
						//Dihedral Angle
					if ((BondedAtom > 2)&&(ConnectionAtoms[3*BondedAtom+1]!=AngleAtom)&&(lFrame->Atoms[iatom].Type>1)&&
						(lFrame->Atoms[ConnectionAtoms[3*BondedAtom+1]].Type>1))
						ConnectionAtoms[3*iatom+2] = ConnectionAtoms[3*BondedAtom+1];
					else {
						if (DihedralAtom != ConnectionAtoms[3*iatom+1])
							ConnectionAtoms[3*iatom+2] = DihedralAtom;
						else
							ConnectionAtoms[3*iatom+2] = AngleAtom;
					}
				}
				Type[3*iatom+2] = 2;
			}
		}
	}
	if (theAtom > 0)
		UpdateInternalValuesAtom(MainData, theAtom);
	else {	//update all the atoms
		Count = 3*lFrame->GetNumAtoms();
		CartesiansToInternals(MainData);
	}
}
void MOPacInternals::AddInternalCoordinate(long whichAtom, long connectedAtom, short type, float value) {
	if ((whichAtom < 0) || (3 * whichAtom + 3 > Capacity())) return; //no room for this atom
	//only an earlier atom can be referred to
	if ((connectedAtom < 0) || (connectedAtom >= whichAtom)) return;
	if ((type < 0)||(type>2)) return; //invalid type
	if (3 * whichAtom + 3 > Count) Count = 3 * whichAtom + 3;
	ConnectionAtoms[3*whichAtom+type] = connectedAtom;
	Values[3*whichAtom+type] = value;
}
bool MOPacInternals::ThirdAtomConnections(int fields, float dihedral, int dihedralFlag, int & con1,
										  int & con2) {
	if (fields >= 9) return true; //both are in their own columns
	if ((fields < 5) || (fields == 8)) return false;
	con1 = 2;
	con2 = 1;
	if (fields >= 6) con1 = (int)dihedral;
	if (fields == 7) con2 = dihedralFlag;
	return true;
}
//Take the given cartesians and connection list and recalculate
//the values of each internal coordinate
void MOPacInternals::CartesiansToInternals(MoleculeData * MainData) {
	Frame * lFrame = MainData->GetCurrentFramePtr();
	if (3*lFrame->GetNumAtoms() > Count) return;
	if (lFrame->GetNumAtoms() < 2) return;
	
	for (long i=1; i<lFrame->GetNumAtoms(); i++) {
		UpdateInternalValuesAtom(MainData, i);
	}
}
void MOPacInternals::UpdateInternalValuesAtom(MoleculeData * MainData, long theAtom) {
	Frame * lFrame = MainData->GetCurrentFramePtr();
	if ((theAtom <= 0) || (theAtom * 3 >= Count)) return; //sanity check
	long BondedAtom, AngleAtom, DihedralAtom;
	float BondLength, BondAngle, Dihedral=0.0;
	CPoint3D BondVector, offset2, offset3;
	//Bond Length
	BondedAtom = ConnectionAtoms[3*theAtom];
	BondVector.x = lFrame->Atoms[BondedAtom].Position.x - lFrame->Atoms[theAtom].Position.x;
	BondVector.y = lFrame->Atoms[BondedAtom].Position.y - lFrame->Atoms[theAtom].Position.y;
	BondVector.z = lFrame->Atoms[BondedAtom].Position.z - lFrame->Atoms[theAtom].Position.z;
	BondLength = BondVector.Magnitude();
	Values[3*theAtom] = BondLength;
	if (theAtom <= 1) return;
	//Bond angle
	AngleAtom = ConnectionAtoms[3*theAtom+1];
	offset2.x = lFrame->Atoms[theAtom].Position.x - lFrame->Atoms[AngleAtom].Position.x;
	offset2.y = lFrame->Atoms[theAtom].Position.y - lFrame->Atoms[AngleAtom].Position.y;
	offset2.z = lFrame->Atoms[theAtom].Position.z - lFrame->Atoms[AngleAtom].Position.z;
	float length3 = offset2.Magnitude();
	offset2.x = lFrame->Atoms[AngleAtom].Position.x - lFrame->Atoms[BondedAtom].Position.x;
	offset2.y = lFrame->Atoms[AngleAtom].Position.y - lFrame->Atoms[BondedAtom].Position.y;
	offset2.z = lFrame->Atoms[AngleAtom].Position.z - lFrame->Atoms[BondedAtom].Position.z;
	float length2 = offset2.Magnitude();
	if ((fabs(BondLength)>0.0001)&&(fabs(length3)>0.0001)&&(fabs(length2)>0.0001)) {
		float Radians = (BondLength*BondLength+length2*length2-length3*length3)/
		(2*BondLength*length2);
		//Make sure the angle is within the allowable values for acos (-1 to 1)
		if (Radians > 1.0) Radians = 1.0;
		else if (Radians < -1.0) Radians = -1.0;
		BondAngle = acos(Radians);
		BondAngle *= kRadToDegree;
	} else BondAngle = 0.0;
	Values[3*theAtom+1] = BondAngle;
	//Dihedral angle
	if (theAtom > 2) {
		DihedralAtom = ConnectionAtoms[3*theAtom+2];
		offset3.x = lFrame->Atoms[DihedralAtom].Position.x - lFrame->Atoms[AngleAtom].Position.x;
		offset3.y = lFrame->Atoms[DihedralAtom].Position.y - lFrame->Atoms[AngleAtom].Position.y;
		offset3.z = lFrame->Atoms[DihedralAtom].Position.z - lFrame->Atoms[AngleAtom].Position.z;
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
		const float SinPJ = Normal1.Magnitude();
		const float SinPK = Normal2.Magnitude();
		//With three atoms in a line there is no dihedral: it is 0, as InternalsToCartesians expects
		if ((SinPJ > kLinearSine) && (SinPK > kLinearSine)) {
			float Dot = DotProduct3D(&Normal1, &Normal2)/(SinPJ*SinPK);
			if (fabs(Dot) <= kCosErrorTolerance) {		//Bad value for a cos
				if (Dot > 0.9999) Dot = 1.0;
				else if (Dot < -0.9999) Dot = -1.0;
				Dihedral = acos(Dot);
				float Pi = acos(-1.0);
				if (fabs(Dihedral) < kZeroTolerance) Dihedral = 0.0;
				else if (fabs(Dihedral-Pi) < kZeroTolerance) Dihedral = Pi;
				float Sense = DotProduct3D(&Normal2, &BondVector);
				if (Sense < 0.0) Dihedral = -Dihedral;
				Dihedral *= 180.0/Pi;
			}
		}
		Values[3 * theAtom + 2] = Dihedral;
	}
}
//Take the connections list and values to create a set of cartesian coordinates
void MOPacInternals::InternalsToCartesians(MoleculeData * MainData, WinPrefs * Prefs,
		long ChangedAtom) {
	Frame * lFrame = MainData->GetCurrentFramePtr();

	const long atoms = lFrame->GetNumAtoms();
	if (atoms < 2) return;
	if (3 * lFrame->GetNumAtoms() > Count) {
		MMP_LOG_WARNING(
			"The z-matrix has %ld atoms and the molecule %ld; its coordinates are unchanged.",
			Count / 3, lFrame->GetNumAtoms());
		return;
	}
	//The atoms before the changed one stay. The rest are placed one by one from there, so
	//what the coordinates leave open (the side of a line an atom is on) stays as it was.
	std::vector<mpAtom> tempAtoms(static_cast<size_t>(atoms));
	for (long i = 0; i < atoms; i++) {
		tempAtoms[i].Type = lFrame->Atoms[i].Type;
		tempAtoms[i].Position = lFrame->Atoms[i].Position;
	}
	for (long i = std::max(ChangedAtom, 1L); i < atoms; i++) {
		const CPoint3D old = lFrame->Atoms[i].Position;
		const double length = Values[3 * i];
		if (i == 1) {
			const CPoint3D & first = tempAtoms[0].Position;
			tempAtoms[1].Position = first + DirectionOf(old - first) * static_cast<float>(length);
			continue;
		}
		const CPoint3D * dihedralAtom =
			(i > 2) ? &tempAtoms[ConnectionAtoms[3 * i + 2]].Position : nullptr;
		tempAtoms[i].Position =
			PlaceByInternals(tempAtoms[ConnectionAtoms[3 * i]].Position,
							 tempAtoms[ConnectionAtoms[3 * i + 1]].Position, dihedralAtom, length,
							 Values[3 * i + 1], (i > 2) ? Values[3 * i + 2] : 0.0, old);
	}
	//rotate/translate the new coordinates to match the existing coords
	if (ChangedAtom < 4)
		MinimizeDifferences(lFrame->Atoms.data(), tempAtoms.data(), atoms, Prefs, atoms);
	for (long i = 0; i < atoms; i++) lFrame->Atoms[i].Position = tempAtoms[i].Position;
}

void MOPacInternals::AppendAtom(MoleculeData * MainData) {
	Frame * lFrame = MainData->GetCurrentFramePtr();
	if (3*lFrame->GetNumAtoms() > Capacity()) {
		const size_t newSize = static_cast<size_t>(3*lFrame->GetNumAtoms() + 12);
		ConnectionAtoms.resize(newSize);
		Values.resize(newSize);
		Type.resize(newSize);
	}
		//Now add the new atoms connections to the end of the list - valid since
		//new atoms are always appended to the end of the atom list
	//The atoms already covered may be fewer than those before the new one, or, after an
	//undo, more.
	const long atoms = lFrame->GetNumAtoms();
	const long firstNew = std::min(Count / 3, atoms - 1);
	Count = 3 * atoms;
	for (long i = firstNew; i < atoms; i++) GuessInit(MainData, i, false);
}
void MOPacInternals::DeleteAtom(MoleculeData * MainData, long WhichAtom) {
	Frame * lFrame = MainData->GetCurrentFramePtr();
	for (long i=WhichAtom; i<lFrame->GetNumAtoms(); i++) {	//pull down the atoms higher in the list
		bool update = false;
		for (long j=0; j<3; j++) {
			ConnectionAtoms[3*i+j] = ConnectionAtoms[3*i+j+3];
			Values[3*i+j] = Values[3*i+j+3];
			Type[3*i+j] = Type[3*i+j+3];
			if (ConnectionAtoms[3*i+j] == WhichAtom) {
				//Have to change the reference to a different atom
				update = true;
				ConnectionAtoms[3*i+j] = -1;
			} else if (ConnectionAtoms[3*i+j] > WhichAtom) ConnectionAtoms[3*i+j]--;	//reduce connection atom count
		}
		if (update)
			GuessInit(MainData, i, true);
	}
	if (Count > 0) Count -= 3;	//reduce the number of internal coordinates
}
void MOPacInternals::UpdateAtoms(MoleculeData * MainData) {
	Frame * lFrame = MainData->GetCurrentFramePtr();
	while (lFrame->GetNumAtoms()*3 > Count) {	//More atoms, just append atoms to the end of the list
		AppendAtom(MainData);
	}
	while (lFrame->GetNumAtoms()*3 < Count) {
		DeleteAtom(MainData, lFrame->GetNumAtoms()+1);
	}
}
/// True if the atom's connections name different atoms that come before it. The
/// first atom needs none, the second one, the third two and the others three.
bool MOPacInternals::ConnectionsAreValid(long theAtom) const {
	const long * connections = &ConnectionAtoms[static_cast<size_t>(3 * theAtom)];
	const long needed = std::min(theAtom, 3L);
	for (long part = 0; part < needed; part++) {
		if ((connections[part] < 0) || (connections[part] >= theAtom)) return false;
		for (long other = 0; other < part; other++)
			if (connections[part] == connections[other]) return false;
	}
	return true;
}
void MOPacInternals::ChangeAtomIndex(MoleculeData * MainData, long OldPosition, long NewPosition) {
	const long atoms = Count / 3;
	if ((OldPosition < 0) || (NewPosition < 0) || (OldPosition >= atoms) ||
		(NewPosition >= atoms) || (OldPosition == NewPosition))
		return;

	//Move the atom's own three entries, and those of the atoms it passes
	const auto moveEntries = [OldPosition, NewPosition](auto & entries) {
		const auto first = entries.begin();
		if (NewPosition < OldPosition)
			std::rotate(first + 3 * NewPosition, first + 3 * OldPosition,
						first + 3 * (OldPosition + 1));
		else
			std::rotate(first + 3 * OldPosition, first + 3 * (OldPosition + 1),
						first + 3 * (NewPosition + 1));
	};
	moveEntries(ConnectionAtoms);
	moveEntries(Values);
	moveEntries(Type);

	//The connections follow the atoms they name to their new positions
	for (long i = 0; i < 3 * atoms; i++) {
		long & connection = ConnectionAtoms[i];
		if (connection == OldPosition)
			connection = NewPosition;
		else if ((connection > OldPosition) && (connection <= NewPosition))
			connection--;
		else if ((connection < OldPosition) && (connection >= NewPosition))
			connection++;
	}

	//Atoms may now name an atom after them, and one that was among the first three has
	//connections it did not need before. Going up the list, GuessInit only relies on
	//atoms that are already right; it keeps the connections that still are.
	for (long i = 1; i < atoms; i++) {
		if (!ConnectionsAreValid(i)) GuessInit(MainData, i, true);
	}
}
