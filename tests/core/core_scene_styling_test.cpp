/*
 * Checks the drawing decisions the scene builder resolves for atoms and
 * bonds: subdued (highlight) and ghost (symmetry edit) state, picking, end
 * caps, the colour split point and the hydrogen-bond colour, plus the
 * annotation colour and sizes.
 *
 * Usage: core_scene_styling_test <MacMolPlt.Prefs.xml> <input file>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Scene.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static bool Near(float a, float b) {return std::fabs(a - b) < 1e-5f;}

class SceneBuilderTestAccess {
public:
	static mpAtom & Atom(Frame & frame, long i) {return frame.Atoms[i];}
	static const Bond & GetBond(const Frame & frame, long i) {return frame.Bonds[i];}
};

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <input>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(argv[2])) <= 0) return 3;
	Frame * frame = data.GetCurrentFramePtr();
	if (!frame || frame->GetNumBonds() < 2) return 3;

	// Plain scene: nothing subdued, ghosted or capped.
	Scene plain = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	bool allPlain = true;
	for (const SceneAtom & atom : plain.atoms) allPlain = allPlain && !atom.subdued && !atom.ghost;
	for (const SceneBond & bond : plain.bonds)
		allPlain = allPlain && !bond.subdued && bond.pickable && !bond.capAtom1 && !bond.capAtom2;
	Check(!plain.atoms.empty() && !plain.bonds.empty() && allPlain,
		  "without display state nothing is subdued, ghosted or capped");

	const RGBColor * hydrogen = gPreferences->GetBondColorLoc(EnumValue(BondOrder::kHydrogenBond));
	Check(Near(plain.bonds[0].sphereColor.r, static_cast<float>(hydrogen->red / 65536.0)),
		  "sphere colour is the hydrogen-bond colour");
	const RGBColor * back = gPreferences->GetBackgroundColorLoc();
	const float level = (static_cast<long>(back->red) + back->green + back->blue) > 70000 ? 0.0f : 1.0f;
	Check(plain.foreground.r == level && plain.foreground.a == 1.0f,
		  "foreground contrasts with the background");

	// The split point is the middle of the part outside the two spheres.
	const SceneBond & bond = plain.bonds[0];
	const SceneAtom * a1 = NULL;
	const SceneAtom * a2 = NULL;
	for (const SceneAtom & atom : plain.atoms) {
		if (atom.index == bond.atom1) a1 = &atom;
		if (atom.index == bond.atom2) a2 = &atom;
	}
	if (!a1 || !a2) return 3;
	const float length = (a2->position - a1->position).Magnitude();
	const float expected = 0.5f + 0.5f * (gPreferences->GetAtomScale() *
		(gPreferences->GetAtomSize(a1->atomType - 1) - gPreferences->GetAtomSize(a2->atomType - 1))) / length;
	Check(Near(bond.splitFraction, expected), "split point from the atom radii and the bond length");

	// Highlighting: select the first atom; its bonds' other ends stay subdued.
	SceneBuilderTestAccess::Atom(*frame, 0).SetSelectState(true);
	SceneDisplayState state;
	state.highlightSelection = true;
	Scene highlighted = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, state);
	Check(!highlighted.atoms[0].subdued && highlighted.atoms[1].subdued,
		  "highlighting subdues unselected atoms only");
	bool bondsSubdued = true;
	for (const SceneBond & b : highlighted.bonds) bondsSubdued = bondsSubdued && b.subdued == !b.selected;
	Check(bondsSubdued && highlighted.highlightSelection, "and unselected bonds");
	Check(!SceneBuilder::BuildMolecularGeometry(data, *gPreferences).atoms[1].subdued,
		  "without the flag nothing is subdued");
	SceneBuilderTestAccess::Atom(*frame, 0).SetSelectState(false);

	// Symmetry editing: an atom that is not symmetry unique is a ghost.
	for (long i = 0; i < frame->GetNumAtoms(); i++)
		SceneBuilderTestAccess::Atom(*frame, i).IsSymmetryUnique(true);
	SceneBuilderTestAccess::Atom(*frame, 1).IsSymmetryUnique(false);
	state = SceneDisplayState();
	state.symmetryEdit = true;
	Scene editing = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, state);
	Check(!editing.atoms[0].ghost && editing.atoms[1].ghost, "symmetry editing ghosts non-unique atoms");
	bool bondsOk = true;
	for (const SceneBond & b : editing.bonds) {
		const bool touchesGhost = b.atom1 == 1 || b.atom2 == 1;
		const bool capsGhostEnd = (b.atom1 == 1 && b.capAtom1) || (b.atom2 == 1 && b.capAtom2);
		const bool capsOther = (b.atom1 != 1 && b.capAtom1) || (b.atom2 != 1 && b.capAtom2);
		bondsOk = bondsOk && b.pickable == !touchesGhost && capsGhostEnd == touchesGhost && !capsOther;
	}
	Check(bondsOk, "bonds to a ghost are not pickable and are capped at the ghost");

	// Halos ring the atoms asked for, outside their spheres, and no other.
	Check(plain.atomHalos.empty() && plain.Dump().find("atom_halo") == std::string::npos,
		  "without display state there are no halos");
	SceneBuilderTestAccess::Atom(*frame, 1).IsSymmetryUnique(true);
	state = SceneDisplayState();
	state.haloAtoms = {2, 0, frame->GetNumAtoms(), -1}; // the last two are no atoms
	Scene ringed = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, state);
	Check(ringed.atomHalos.size() == 2 && ringed.atomHalos[0].atomIndex == 0 &&
			  ringed.atomHalos[1].atomIndex == 2,
		  "halos of the atoms asked for, by atom index");
	bool outside = true;
	for (const SceneAtomHalo & halo : ringed.atomHalos) {
		const SceneAtom & atom = ringed.atoms[static_cast<size_t>(halo.atomIndex)];
		outside = outside && halo.radius > atom.drawnRadius && halo.position.x == atom.position.x &&
				  halo.position.y == atom.position.y && halo.position.z == atom.position.z;
	}
	Check(outside, "a halo is around its atom and larger");
	Check(!ringed.atoms[1].subdued && ringed.Dump().find("atom_halo 2 ") != std::string::npos,
		  "halos subdue nothing and are in the dump");
	SceneDisplayState colored = state;
	colored.haloColors = {SceneColor{0.0f, 1.0f, 0.0f, 1.0f}}; // of atom 2, asked for first
	const Scene twoColors = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, colored);
	Check(twoColors.atomHalos[1].color == colored.haloColors[0] &&
			  twoColors.atomHalos[0].color == ringed.atomHalos[0].color,
		  "a halo has the colour given for its atom, or the usual one");
	WinPrefs wire = *gPreferences;
	wire.DrawWireFrame(true);
	const Scene thin = SceneBuilder::BuildMolecularGeometry(data, wire, state);
	Check(thin.atomHalos.size() == 2 && thin.atomHalos[0].radius > thin.atoms[0].drawnRadius,
		  "wireframe has halos too");
	SceneBuilderTestAccess::Atom(*frame, 0).SetInvisibility(true);
	SceneBuilderTestAccess::Atom(*frame, 2).IsSymmetryUnique(false);
	state.symmetryEdit = true;
	Check(SceneBuilder::BuildMolecularGeometry(data, *gPreferences, state).atomHalos.empty(),
		  "hidden atoms and symmetry ghosts have no halo");
	SceneBuilderTestAccess::Atom(*frame, 0).SetInvisibility(false);
	SceneBuilderTestAccess::Atom(*frame, 2).IsSymmetryUnique(true);

	// A single bond built for the preview matches the same bond in the scene.
	const Bond & first = SceneBuilderTestAccess::GetBond(*frame, plain.bonds[0].index);
	const Scene preview = SceneBuilder::BuildBond(first, SceneBuilderTestAccess::Atom(*frame, first.Atom1),
												  SceneBuilderTestAccess::Atom(*frame, first.Atom2), *gPreferences);
	Check(preview.bonds.size() == 1 && preview.atoms.size() == 2 &&
		  preview.bonds[0].splitFraction == plain.bonds[0].splitFraction &&
		  preview.bonds[0].color1.r == plain.bonds[0].color1.r,
		  "BuildBond agrees with the full scene");

	std::printf("%d failure(s)\n", gFailures);
	return gFailures ? 1 : 0;
}
