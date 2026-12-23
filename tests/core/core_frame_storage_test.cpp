/*
 * Checks how a Frame owns its surfaces, gradient and special atom offsets:
 * surfaces keep their order and IDs and can be found by index and by ID,
 * deleting one in the middle leaves the others in place, everything the frame
 * holds is released with it (run under ASan/LSan to see leaks), and the
 * atoms, bonds and special atom offsets stay together as atoms come and go.
 *
 * Usage: core_frame_storage_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "Frame.h"
#include "Geometries.h"
#include "Gradient.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "SurfaceTypes.h"
#include "TestPrefs.h"

#include <cstdio>
#include <memory>
#include <string>
#include <type_traits>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static_assert(!std::is_copy_constructible<Frame>::value, "a frame owns its surfaces and has an identity");
static_assert(!std::is_copy_assignable<Frame>::value, "a frame owns its surfaces and has an identity");

class SceneBuilderTestAccess {
public:
	static const std::vector<CPoint3D> & SpecialAtoms(const Frame & f) {return f.SpecialAtoms;}
	static bool HasGradient(const Frame & f) {return f.Gradient != nullptr;}
	static const mpAtom & Atom(const Frame & f, long i) {return f.Atoms[i];}
	static const Bond & GetBond(const Frame & f, long i) {return f.Bonds[i];}
};

/// A surface that reports its destruction.
class Tracked : public General2DSurface {
public:
	Tracked(int & destroyed, long id) : General2DSurface(gPreferences), mDestroyed(destroyed) {SetSurfaceID(id);}
	~Tracked() override {mDestroyed++;}
private:
	int & mDestroyed;
};

static void TestSurfaceList() {
	int destroyed = 0;
	{
		Frame frame(nullptr);
		Check(frame.GetNumSurfaces() == 0 && frame.GetSurface(0) == nullptr,
			  "a new frame has no surfaces");

		Tracked * a = frame.AppendSurface(std::make_unique<Tracked>(destroyed, 11));
		Tracked * b = frame.AppendSurface(std::make_unique<Tracked>(destroyed, 22));
		Tracked * c = frame.AppendSurface(std::make_unique<Tracked>(destroyed, 33));
		Tracked * d = frame.AppendSurface(std::make_unique<Tracked>(destroyed, 44));
		Check(frame.AppendSurface(std::unique_ptr<Tracked>()) == nullptr && frame.GetNumSurfaces() == 4,
			  "appending a null surface changes nothing");
		Check(frame.GetNumSurfaces() == 4, "four surfaces appended");
		Check(frame.GetSurface(0) == a && frame.GetSurface(1) == b && frame.GetSurface(2) == c && frame.GetSurface(3) == d,
			  "surfaces keep the order they were appended in");
		Check(frame.GetSurface(4) == nullptr && frame.GetSurface(-1) == nullptr, "an index outside the list finds nothing");
		const Frame & cframe = frame;
		Check(cframe.GetSurface(2) == c, "the const accessor finds the same surface");
		Check(frame.GetSurfaceWithID(33) == c && frame.GetSurfaceWithID(11) == a, "lookup by ID");
		Check(frame.GetSurfaceWithID(99) == nullptr, "lookup of an unknown ID finds nothing");

		frame.DeleteSurface(1);
		Check(destroyed == 1 && frame.GetNumSurfaces() == 3, "deleting a surface in the middle destroys it");
		Check(frame.GetSurface(0) == a && frame.GetSurface(1) == c && frame.GetSurface(2) == d,
			  "the others keep their order after a middle deletion");
		Check(frame.GetSurfaceWithID(22) == nullptr && frame.GetSurfaceWithID(33) == c,
			  "IDs of the others are unchanged");

		frame.DeleteSurfaceWithID(44);
		Check(destroyed == 2 && frame.GetNumSurfaces() == 2 && frame.GetSurface(1) == c,
			  "deleting the last surface by ID");
		frame.DeleteSurfaceWithID(44);
		frame.DeleteSurface(7);
		frame.DeleteSurface(-1);
		Check(destroyed == 2 && frame.GetNumSurfaces() == 2, "deleting what is not there does nothing");

		Tracked * e = frame.AppendSurface(std::make_unique<Tracked>(destroyed, 55));
		Check(frame.GetSurface(2) == e, "a new surface goes to the end after deletions");
		frame.DeleteSurface(0);
		Check(destroyed == 3 && frame.GetSurface(0) == c && frame.GetNumSurfaces() == 2, "deleting the first surface");
	}
	Check(destroyed == 5, "destroying the frame destroys the surfaces it still holds");
}

static void TestDeleteAtomsClearsSurfaces() {
	int destroyed = 0;
	Frame frame(nullptr);
	frame.AppendSurface(std::make_unique<Tracked>(destroyed, 1));
	frame.AppendSurface(std::make_unique<Tracked>(destroyed, 2));
	frame.AddAtom(1, CPoint3D(0.0f, 0.0f, 0.0f));
	Check(destroyed == 2 && frame.GetNumSurfaces() == 0, "adding an atom discards the surfaces");
}

static void TestGradient() {
	Frame frame(nullptr);
	Check(!SceneBuilderTestAccess::HasGradient(frame) && !frame.HasRMSGradient(), "a new frame has no gradient");
	frame.SetRMSGradient(0.25f);
	Check(SceneBuilderTestAccess::HasGradient(frame) && frame.HasRMSGradient() && frame.GetRMSGradient() == 0.25f,
		  "setting the RMS creates the gradient");
	frame.SetMaximumGradient(0.5f);
	Check(frame.HasMaxGradient() && frame.GetMaxGradient() == 0.5f && frame.GetRMSGradient() == 0.25f,
		  "setting the maximum keeps the RMS");
}

static void TestSpecialAtoms() {
	Frame frame(nullptr);
	Check(SceneBuilderTestAccess::SpecialAtoms(frame).empty(), "a new frame has no special atoms");
	Check(!frame.AddSpecialAtom(CPoint3D(1.0f, 2.0f, 3.0f), -1), "a negative atom number is refused");
	for (int i = 0; i < 3; i++) frame.AddAtom(1, CPoint3D(float(i), 0.0f, 0.0f));
	Check(frame.AddSpecialAtom(CPoint3D(1.0f, 2.0f, 3.0f), 2), "a special atom inside the allocation is stored");
	const std::vector<CPoint3D> & special = SceneBuilderTestAccess::SpecialAtoms(frame);
	Check(!special.empty() && special[2].x == 1.0f && special[2].y == 2.0f && special[2].z == 3.0f,
		  "the offset is stored at the atom's index");
	const std::size_t first = special.size();
	Check(!frame.AddSpecialAtom(CPoint3D(), static_cast<long>(first)), "an atom number past the allocation is refused");
	for (int i = 3; i < 40; i++) frame.AddAtom(1, CPoint3D(float(i), 0.0f, 0.0f));
	Check(frame.AddSpecialAtom(CPoint3D(4.0f, 5.0f, 6.0f), 39), "a special atom past the first allocation, after growth, is stored");
	Check(special.size() > first && special[39].z == 6.0f && special[2].x == 1.0f,
		  "the vector grew with the allocation and kept earlier offsets");
}

static void TestDeleteAtomInMiddle() {
	Frame frame(nullptr);
	//Atom i has type i+1 and x = 10*i, so a shifted atom is recognisable by either
	for (int i = 0; i < 6; i++) frame.AddAtom(i + 1, CPoint3D(10.0f * i, float(i), -float(i)));
	frame.AddBond(0, 1);
	frame.AddBond(1, 3);
	frame.AddBond(2, 4);
	frame.AddBond(3, 5);
	frame.AddBond(4, 5);
	frame.SetAtomSelection(4, true);
	Check(frame.GetNumAtoms() == 6 && frame.GetNumBonds() == 5, "six atoms and five bonds before deleting");

	frame.DeleteAtom(2);
	Check(frame.GetNumAtoms() == 5, "one atom fewer after the deletion");
	const int oldIndex[5] = {0, 1, 3, 4, 5};
	bool same = true;
	for (int i = 0; i < 5; i++) {
		const mpAtom & a = SceneBuilderTestAccess::Atom(frame, i);
		const int o = oldIndex[i];
		same = same && a.Type == o + 1 && a.Position.x == 10.0f * o && a.Position.y == float(o) && a.Position.z == -float(o);
	}
	Check(same, "the atoms above the deleted one moved down with type and position intact");
	Check(frame.GetAtomSelection(3) && frame.GetNumAtomsSelected() == 1, "the selection moved with its atom");

	//AddBond stores the higher atom first. Bonds to the deleted atom are gone, the others are renumbered
	Check(frame.GetNumBonds() == 4, "the bond to the deleted atom is removed");
	const long expected[4][2] = {{1, 0}, {2, 1}, {4, 2}, {4, 3}};
	bool bondsOk = frame.GetNumBonds() == 4;
	for (int i = 0; bondsOk && i < 4; i++)
		bondsOk = SceneBuilderTestAccess::GetBond(frame, i).Atom1 == expected[i][0] && SceneBuilderTestAccess::GetBond(frame, i).Atom2 == expected[i][1];
	Check(bondsOk, "the remaining bonds are renumbered");

	frame.DeleteAtom(4);
	Check(frame.GetNumAtoms() == 4 && SceneBuilderTestAccess::Atom(frame, 3).Type == 5, "deleting the last atom leaves the others alone");
	frame.DeleteAtom(0);
	Check(frame.GetNumAtoms() == 3 && SceneBuilderTestAccess::Atom(frame, 0).Type == 2 && SceneBuilderTestAccess::Atom(frame, 2).Type == 5,
		  "deleting the first atom shifts all the others");
}

static void TestAllocationGrowthKeepsAtomsAndBonds() {
	Frame frame(nullptr);
	for (int i = 0; i < 70; i++) frame.AddAtom(1 + i % 5, CPoint3D(float(i), 0.0f, 0.0f));
	for (int i = 0; i + 1 < 70; i++) frame.AddBond(i, i + 1);
	bool ok = frame.GetNumAtoms() == 70 && frame.GetNumBonds() == 69;
	for (int i = 0; ok && i < 70; i++) ok = SceneBuilderTestAccess::Atom(frame, i).Position.x == float(i) && SceneBuilderTestAccess::Atom(frame, i).Type == 1 + i % 5;
	for (int i = 0; ok && i < 69; i++) ok = SceneBuilderTestAccess::GetBond(frame, i).Atom1 == i + 1 && SceneBuilderTestAccess::GetBond(frame, i).Atom2 == i;
	Check(ok, "atoms and bonds survive the growth of their arrays");
}

static void TestInsertAtomInMiddle() {
	Frame frame(nullptr);
	for (int i = 0; i < 4; i++) frame.AddAtom(i + 1, CPoint3D(10.0f * i, 0.0f, 0.0f));
	frame.AddBond(0, 1);
	frame.AddBond(1, 2);
	frame.AddBond(2, 3);
	frame.SetTargetAtom(2);
	Check(frame.AddAtom(8, CPoint3D(55.0f, 0.0f, 0.0f), 2) != nullptr && frame.GetNumAtoms() == 5, "an atom is inserted in the middle");
	bool order = true;
	const int type[5] = {1, 2, 8, 3, 4};
	for (int i = 0; i < 5; i++) order = order && SceneBuilderTestAccess::Atom(frame, i).Type == type[i];
	Check(order && SceneBuilderTestAccess::Atom(frame, 2).Position.x == 55.0f, "the new atom sits at the index and the others moved up in order");
	const long expected[3][2] = {{1, 0}, {3, 1}, {4, 3}};
	bool bondsOk = frame.GetNumBonds() == 3;
	for (int i = 0; bondsOk && i < 3; i++)
		bondsOk = SceneBuilderTestAccess::GetBond(frame, i).Atom1 == expected[i][0] && SceneBuilderTestAccess::GetBond(frame, i).Atom2 == expected[i][1];
	Check(bondsOk, "bonds to the atoms above the insertion are renumbered");
	Check(frame.GetTargetAtom() == 3, "the targeted atom is renumbered");

	//An atom or position handed in by reference may live in the frame's own storage, which the insertion moves
	const float x3 = SceneBuilderTestAccess::Atom(frame, 3).Position.x;
	frame.AddAtom(SceneBuilderTestAccess::Atom(frame, 0), 1, &SceneBuilderTestAccess::Atom(frame, 3).Position);
	Check(SceneBuilderTestAccess::Atom(frame, 1).Position.x == x3 && SceneBuilderTestAccess::Atom(frame, 1).Type == 1,
		  "an atom of the frame can be copied into the frame with a position of the frame");
	const CPoint3D where(1.0f, 2.0f, 3.0f);
	while (frame.GetNumAtoms() < 200) frame.AddAtom(SceneBuilderTestAccess::Atom(frame, 0), 1, &where);
	Check(frame.GetNumAtoms() == 200 && SceneBuilderTestAccess::Atom(frame, 1).Type == 1 &&
		  SceneBuilderTestAccess::Atom(frame, 1).Position.z == 3.0f && SceneBuilderTestAccess::Atom(frame, 0).Type == 1,
		  "copying an atom of the frame into the frame survives the storage growing");
}

static void TestSpecialAtomsFollowTheirAtoms() {
	Frame frame(nullptr);
	for (int i = 0; i < 5; i++) frame.AddAtom(1, CPoint3D(float(i), 0.0f, 0.0f));
	frame.AddSpecialAtom(CPoint3D(0.0f, 0.0f, 100.0f), 0);
	frame.AddSpecialAtom(CPoint3D(0.0f, 0.0f, 103.0f), 3);
	frame.AddSpecialAtom(CPoint3D(0.0f, 0.0f, 104.0f), 4);
	const std::vector<CPoint3D> & special = SceneBuilderTestAccess::SpecialAtoms(frame);
	Check(special.size() == 5, "the offsets cover every atom once there is one");

	//Inserting at 2 moves old atoms 2, 3, 4 to 3, 4, 5: their offsets move with them
	frame.AddAtom(1, CPoint3D(9.0f, 0.0f, 0.0f), 2);
	Check(special.size() == 6 && special[0].z == 100.0f && special[2].z == 0.0f && special[4].z == 103.0f && special[5].z == 104.0f,
		  "inserting an atom in the middle inserts an empty offset for it and moves the later offsets up");

	//Deleting atom 0 moves everything down, deleting atom 4 (old atom 3) takes its offset with it
	frame.DeleteAtom(0);
	Check(special.size() == 5 && special[0].z == 0.0f && special[3].z == 103.0f && special[4].z == 104.0f,
		  "deleting the first atom removes its offset and moves the others down");
	frame.DeleteAtom(3);
	Check(special.size() == 4 && special[3].z == 104.0f && special[2].z == 0.0f,
		  "deleting an atom in the middle removes its own offset, not the last one");

	frame.AddAtom(1, CPoint3D(), -1);
	Check(special.size() == 5 && special[4].z == 0.0f && special[3].z == 104.0f, "appending an atom appends an empty offset");
	Check(frame.AddSpecialAtom(CPoint3D(1.0f, 1.0f, 1.0f), 4) && special[4].x == 1.0f, "the appended atom can have an offset");
}

static void TestReorderAtomListMovesOffsets() {
	for (long target : {3L, 0L}) {
		MoleculeData data(nullptr);
		Frame * frame = data.GetCurrentFramePtr();
		// The atom type tells the atoms apart: 1..4 at offsets with z = 10 * type
		for (int i = 0; i < 4; i++) frame->AddAtom(i + 1, CPoint3D(float(i), 0.0f, 0.0f));
		for (long i = 0; i < 4; i++) frame->AddSpecialAtom(CPoint3D(0.0f, 0.0f, 10.0f * float(i + 1)), i);
		const long from = (target == 3) ? 1 : 2;
		data.ReorderAtomList(from, target);
		const std::vector<CPoint3D> & special = SceneBuilderTestAccess::SpecialAtoms(*frame);
		bool together = special.size() == 4;
		for (long i = 0; together && i < 4; i++)
			together = special[i].z == 10.0f * float(SceneBuilderTestAccess::Atom(*frame, i).Type);
		Check(together, "moving an atom to " + std::to_string(target) + " moves its special atom offset with it");
	}
	// With no offsets stored the list stays empty
	MoleculeData plain(nullptr);
	Frame * frame = plain.GetCurrentFramePtr();
	for (int i = 0; i < 3; i++) frame->AddAtom(1, CPoint3D(float(i), 0.0f, 0.0f));
	plain.ReorderAtomList(0, 2);
	Check(SceneBuilderTestAccess::SpecialAtoms(*frame).empty(), "reordering atoms without offsets stores none");
}

/// Matrix2D owns an array: it is released with delete[] (ASan reports a plain delete as
/// alloc-dealloc-mismatch), and copying, assigning and re-initializing keep the values.
static void TestMatrix2DStorage() {
	const float values[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
	Matrix2D a(2, 3, values);
	Matrix2D b(a);
	Matrix2D c;
	c = a;
	c.Init(3, 2, values);	//replaces the array it already holds
	Matrix2D t = a.Transpose();
	Check(b.nrows == 2 && b.ncols == 3 && b.data[5] == 6.0f, "Matrix2D copy keeps its shape and values");
	Check(c.nrows == 3 && c.ncols == 2 && c.data[5] == 6.0f, "Matrix2D::Init replaces the contents");
	Check(t.nrows == 3 && t.ncols == 2 && t.data[1] == 4.0f && t.data[2] == 2.0f, "Matrix2D::Transpose swaps rows and columns");
	Matrix2D z(2, 2);
	Check(z.data.size() == 4 && z.data[3] == 0.0f, "a Matrix2D made from a shape starts zero-filled");
	c.Init(2, 3, c.data.data());	//reshapes from its own values
	Check(c.nrows == 2 && c.ncols == 3 && c.data.size() == 6 && c.data[4] == 5.0f, "Matrix2D::Init may read from the matrix's own array");
}

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;
	TestMatrix2DStorage();
	TestSurfaceList();
	TestDeleteAtomsClearsSurfaces();
	TestGradient();
	TestSpecialAtoms();
	TestDeleteAtomInMiddle();
	TestAllocationGrowthKeepsAtomsAndBonds();
	TestInsertAtomInMiddle();
	TestSpecialAtomsFollowTheirAtoms();
	TestReorderAtomListMovesOffsets();
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
