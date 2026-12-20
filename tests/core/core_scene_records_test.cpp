/*
 * Checks the typed records of the scene: the enums that replaced integer
 * codes, and what the builder puts in them for a small model.
 *
 * Usage: core_scene_records_test <MacMolPlt.Prefs.xml> <input file>
 *            <input file with normal modes>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Scene.h"
#include "SurfaceTypes.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <variant>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

class SceneBuilderTestAccess {
public:
	static General3DSurface * MakeTriangleSurface() {
		General3DSurface * surface = new General3DSurface(gPreferences);
		surface->SetLabel("triangle");
		surface->SetVisibility(true);
		surface->SolidSurface(true);
		surface->UseSurfaceNormals(false);
		surface->SetContourValue(0.5f);
		surface->NumVertices = 3;
		surface->ContourAllocation = 3;
		surface->ContourHndl = new CPoint3D[3]{
			CPoint3D(0.0f, 0.0f, 0.0f), CPoint3D(1.0f, 0.0f, 0.0f), CPoint3D(0.0f, 1.0f, 0.0f)};
		surface->NumPosContourTriangles = 1;
		surface->NumNegContourTriangles = 0;
		surface->VertexAllocation = 3;
		surface->VertexList = new long[3]{0, 1, 2};
		return surface;
	}
	static void AddAnnotations(MoleculeData & data) {
		data.Annotations.push_back(new AnnotationMarker(0));
		data.Annotations.push_back(new AnnotationLength(0, 1));
		data.Annotations.push_back(new AnnotationAngle(0, 1, 2));
		data.Annotations.push_back(new AnnotationLength(0, 99));	// no such atom
		data.Annotations.push_back(new AnnotationMarker(1));
	}
};


/// A 4 x 4 grid of f = x, contoured at 0.5.
class Fixture2D : public General2DSurface {
public:
	Fixture2D() : General2DSurface(gPreferences) {
		SetVisibility(true);
		NumGridPoints = 4;
		AllocateGrid(16);
		for (long i = 0; i < 4; i++)
			for (long j = 0; j < 4; j++) Grid[i * 4 + j] = static_cast<float>(i) / 3.0f;
		GridMin = 0.0f;
		GridMax = 1.0f;
		MaxContourValue = 0.5f;
		NumContours = 1;
		Origin = CPoint3D(0.0f, 0.0f, 0.0f);
		XInc = CPoint3D(1.0f, 0.0f, 0.0f);
		YInc = CPoint3D(0.0f, 1.0f, 0.0f);
	}
};

/// Five samples along the x axis.
class Fixture1D : public TEDensity1DSurface {
public:
	Fixture1D() : TEDensity1DSurface(gPreferences) {
		SetVisibility(true);
		NumGridPoints = 5;
		AllocateGrid(5);
		for (long i = 0; i < 5; i++) Grid[i] = 0.25f * static_cast<float>(i);
		GridMin = 0.0f;
		GridMax = 1.0f;
		MaxContourValue = 2.0f;
		Scale = 1.0f;
		Start = CPoint3D(0.0f, 0.0f, 0.0f);
		End = CPoint3D(4.0f, 0.0f, 0.0f);
	}
};

static void CheckSurfaceKinds(MoleculeData & data) {
	Frame * frame = data.GetCurrentFramePtr();
	General3DSurface * volume = SceneBuilderTestAccess::MakeTriangleSurface();
	frame->AppendSurface(volume);
	frame->AppendSurface(new Fixture2D);
	frame->AppendSurface(new Fixture1D);
	const Scene scene = SceneBuilder::Build(data, *gPreferences);
	Check(scene.surfaces.size() == 3, "all three surfaces are in the scene");
	if (scene.surfaces.size() != 3) return;

	const SceneSurface3D * mesh = std::get_if<SceneSurface3D>(&scene.surfaces[0]);
	const SceneSurface2D * lines = std::get_if<SceneSurface2D>(&scene.surfaces[1]);
	const SceneSurface1D * plot = std::get_if<SceneSurface1D>(&scene.surfaces[2]);
	Check(mesh && lines && plot, "records keep the model's order and each has its own kind");
	if (!mesh || !lines || !plot) return;
	Check(SurfaceDimensions(scene.surfaces[0]) == 3 && SurfaceDimensions(scene.surfaces[1]) == 2 &&
		  SurfaceDimensions(scene.surfaces[2]) == 1, "the dimension follows the kind");
	Check(mesh->type == SceneSurfaceType::General3D && lines->type == SceneSurfaceType::General2D &&
		  plot->type == SceneSurfaceType::TotalDensity1D, "the surface type is an enum");
	Check(SurfaceHeader(scene.surfaces[0]).label == "triangle" &&
		  SurfaceHeader(scene.surfaces[0]).visible &&
		  SurfaceHeader(scene.surfaces[0]).surfaceId == volume->GetUniqueID(),
		  "the shared header carries label, visibility and identity");
	Check(mesh->mesh.indices.size() == 3 && mesh->vertices.size() == 3,
		  "a 3D record holds the raw and the resolved mesh");
	Check(lines->gridPoints == 4 && lines->grid.size() == 16 && !lines->contourLines.empty(),
		  "a 2D record holds its grid and traced contour lines");
	Check(SurfaceHeader(scene.surfaces[0]).index == 0 && SurfaceHeader(scene.surfaces[1]).index == 1 &&
		  SurfaceHeader(scene.surfaces[2]).index == 2, "surfaces carry their position in the frame");
	Check(SurfaceHandlePickId(scene.surfaces[2], 1) == ScenePickId::Surface(2, 1) &&
		  SurfaceHandlePickId(scene.surfaces[2], kSurfaceHandleCount).IsNone() &&
		  SurfaceHandlePickId(scene.surfaces[0], 0).IsNone() &&
		  SurfaceHandlePickId(scene.surfaces[1], 0).IsNone(),
		  "a 1D surface has two pickable handles; the other kinds none");
	Check(plot->gridPoints == 5 && plot->grid.size() == 5 && plot->profile.segments.size() == 4,
		  "a 1D record holds its grid and profile");
}

static bool Same(float a, float b) {return std::fabs(a - b) < 1e-6f;}

/// The two radii of an atom per style: the sphere radius is the display size
/// whatever the style; the drawn radius is that in ball-and-stick and the bond
/// radius (the rounded end of the bonds) in wireframe.
static void CheckAtomRadii(MoleculeData & data) {
	const Scene ballAndStick = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	bool sphere = !ballAndStick.atoms.empty();
	bool drawn = true;
	for (const SceneAtom & atom : ballAndStick.atoms) {
		const float size = gPreferences->GetAtomScale() * gPreferences->GetAtomSize(atom.atomType - 1);
		sphere = sphere && Same(atom.sphereRadius, size);
		drawn = drawn && Same(atom.drawnRadius, size) && atom.sphereDrawn == atom.visible;
	}
	Check(sphere, "the sphere radius is the atom scale times the element's size");
	Check(drawn, "in ball-and-stick the drawn radius is the sphere radius, and a visible atom is drawn");

	gPreferences->DrawWireFrame(true);
	const Scene wireframe = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	gPreferences->DrawWireFrame(false);
	bool unchanged = wireframe.atoms.size() == ballAndStick.atoms.size();
	bool capped = unchanged;
	for (size_t i = 0; unchanged && i < wireframe.atoms.size(); i++) {
		unchanged = unchanged &&
			Same(wireframe.atoms[i].sphereRadius, ballAndStick.atoms[i].sphereRadius);
		capped = capped && Same(wireframe.atoms[i].drawnRadius, gPreferences->GetQD3DBondWidth()) &&
			!wireframe.atoms[i].sphereDrawn;
	}
	Check(unchanged, "wireframe leaves the sphere radius alone");
	Check(capped, "in wireframe the drawn radius is the bond radius and no sphere is drawn");

	const long hydrogen = 0;
	const long oldSize = gPreferences->GetAtomSize(hydrogen);
	gPreferences->SetAtomSize(hydrogen, 0);
	const Scene tiny = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	gPreferences->SetAtomSize(hydrogen, oldSize);
	bool hiddenSphere = false;
	bool otherSpheres = true;
	for (const SceneAtom & atom : tiny.atoms) {
		if (atom.atomType == 1) hiddenSphere = !atom.sphereDrawn && Same(atom.sphereRadius, 0.0f);
		else otherSpheres = otherSpheres && atom.sphereDrawn == atom.visible;
	}
	Check(hiddenSphere && otherSpheres, "an atom too small to see is not drawn, the others still are");
}

static void CheckFindAtom(const MoleculeData & data) {
	const Scene scene = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	bool found = !scene.atoms.empty();
	for (const SceneAtom & atom : scene.atoms) found = found && scene.FindAtom(atom.index) == &atom;
	Check(found, "FindAtom finds each atom by its model index");
	Check(!scene.FindAtom(-1) && !scene.FindAtom(1000000), "and nothing for an index not in the scene");
}

/// The arrow of a normal mode starts inside the atom's sphere; with no sphere
/// (wireframe) it starts at the atom's centre.
static void CheckVectorStart(MoleculeData & data) {
	data.SetDrawMode(true);
	Scene scene = SceneBuilder::Build(data, *gPreferences);
	bool inside = !scene.vectors.empty();
	for (const SceneVector & vector : scene.vectors) {
		const SceneAtom * atom = scene.FindAtom(vector.atomIndex);
		inside = inside && atom && Same(vector.startOffset, 0.95f * atom->sphereRadius);
	}
	Check(inside, "a vector starts at 95% of its atom's sphere radius");
	gPreferences->DrawWireFrame(true);
	scene = SceneBuilder::Build(data, *gPreferences);
	gPreferences->DrawWireFrame(false);
	bool centred = !scene.vectors.empty();
	for (const SceneVector & vector : scene.vectors) centred = centred && vector.startOffset == 0.0f;
	Check(centred, "in wireframe it starts at the centre");
}

static void CheckAnnotationTypes(MoleculeData & data) {
	Check(ToSceneAnnotationType(MP_ANNOTATION_MARKER) == SceneAnnotationType::Marker &&
		  ToSceneAnnotationType(MP_ANNOTATION_LENGTH) == SceneAnnotationType::Length &&
		  ToSceneAnnotationType(MP_ANNOTATION_ANGLE) == SceneAnnotationType::Angle &&
		  ToSceneAnnotationType(MP_ANNOTATION_DIHEDRAL) == SceneAnnotationType::Dihedral,
		  "annotation types convert one to one");
	Check(ToSceneAnnotationType(MP_ANNOTATION) == SceneAnnotationType::Unknown &&
		  ToSceneAnnotationType(99) == SceneAnnotationType::Unknown,
		  "the generic and unknown annotation types are Unknown");
	SceneBuilderTestAccess::AddAnnotations(data);
	const std::vector<SceneAnnotation> annotations =
		SceneBuilder::BuildAnnotations(data, *gPreferences);
	Check(annotations.size() == 4 &&
		  annotations[0].type == SceneAnnotationType::Marker &&
		  annotations[1].type == SceneAnnotationType::Length &&
		  annotations[2].type == SceneAnnotationType::Angle &&
		  annotations[3].type == SceneAnnotationType::Marker,
		  "built annotations carry their type, and one on a missing atom is left out");
	Check(annotations.size() == 4 && annotations[2].index == 2 && annotations[3].index == 4 &&
		  annotations[3].PickId() == ScenePickId::Annotation(4),
		  "an annotation keeps its model index although one before it was left out");
}

static void CheckPickIds(MoleculeData & data) {
	Scene scene = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	bool atoms = !scene.atoms.empty();
	for (const SceneAtom & atom : scene.atoms)
		atoms = atoms && atom.PickId() == ScenePickId::Atom(static_cast<uint32_t>(atom.index)) &&
			atom.IsPickable() == atom.visible;
	Check(atoms, "an atom's pick id is its model index, and a drawn atom can be picked");
	bool bonds = !scene.bonds.empty();
	for (const SceneBond & bond : scene.bonds)
		bonds = bonds && bond.PickId() == ScenePickId::Bond(static_cast<uint32_t>(bond.index)) &&
			bond.IsPickable();
	Check(bonds, "a bond's pick id is its model index");

	SceneAtom blank;
	Check(blank.PickId().IsNone() && SceneBond().PickId().IsNone() &&
		  SceneAnnotation().PickId().IsNone(), "a record without an index has no pick id");
	SceneAtom ghost = scene.atoms[0];
	ghost.ghost = true;
	SceneAtom hidden = scene.atoms[0];
	hidden.sphereDrawn = false;
	Check(!ghost.IsPickable() && !hidden.IsPickable(), "ghosts and atoms with no sphere cannot be picked");
	SceneBond blocked = scene.bonds[0];
	blocked.pickable = false;
	Check(!blocked.IsPickable(), "a bond between symmetry ghosts cannot be picked");

	gPreferences->DrawWireFrame(true);
	scene = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	gPreferences->DrawWireFrame(false);
	bool none = !scene.atoms.empty();
	for (const SceneAtom & atom : scene.atoms) none = none && !atom.IsPickable();
	Check(none, "wireframe draws no atom spheres, so none is picked");

	gPreferences->ShowAtomNumberLabels(true);
	const Scene labelled = SceneBuilder::Build(data, *gPreferences);
	gPreferences->ShowAtomNumberLabels(false);
	bool labels = !labelled.overlays.empty();
	for (const SceneOverlay & overlay : labelled.overlays)
		labels = labels && overlay.atomIndex >= 0 && labelled.FindAtom(overlay.atomIndex);
	Check(labels, "an atom's label names its atom");
}

static void CheckSelectionNames() {
	const ScenePickId ids[] = {
		ScenePickId::Atom(0), ScenePickId::Atom(41), ScenePickId::Bond(7),
		ScenePickId::Annotation(3), ScenePickId::Surface(2, 0), ScenePickId::Surface(2, 1),
		ScenePickId::BondSite(5, 0), ScenePickId::BondSite(5, 5)};
	bool roundTrip = true;
	for (const ScenePickId & id : ids) {
		const SelectionNames names = ToSelectionNames(id);
		roundTrip = roundTrip && names.count >= 2 &&
			FromSelectionNames(names.names, names.count) == id;
	}
	Check(roundTrip, "every pick id survives the trip through GL selection names");
	Check(ToSelectionNames(ScenePickId()).count == 0 &&
		  FromSelectionNames(nullptr, 0).IsNone(), "no id is no names");

	// The names the renderer pushes and the canvas read before the pick id.
	SelectionNames names = ToSelectionNames(ScenePickId::Atom(5));
	Check(names.count == 2 && names.names[0] == MMP_ATOM && names.names[1] == 6,
		  "an atom is (atom, index + 1)");
	names = ToSelectionNames(ScenePickId::BondSite(3, 2));
	Check(names.count == 3 && names.names[0] == MMP_ATOM && names.names[1] == 4 &&
		  names.names[2] == 3, "a bond site is (atom, index + 1, site + 1)");
	names = ToSelectionNames(ScenePickId::Surface(1, 1));
	Check(names.count == 3 && names.names[0] == MMP_1DSURFACE && names.names[1] == 2 &&
		  names.names[2] == 2, "a surface handle is (1D surface, index + 1, handle + 1)");
	names = ToSelectionNames(ScenePickId::Bond(0));
	Check(names.count == 2 && names.names[0] == MMP_BOND && names.names[1] == 1, "a bond");
	names = ToSelectionNames(ScenePickId::Annotation(0));
	Check(names.count == 2 && names.names[0] == MMP_ANNOTATION && names.names[1] == 1, "an annotation");

	const uint32_t nothing[] = {MMP_NULL, 4};
	const uint32_t noIndex[] = {MMP_ATOM, 0};
	const uint32_t unknown[] = {99, 4};
	const uint32_t farHandle[] = {MMP_1DSURFACE, 1, 3};
	const uint32_t bareSurface[] = {MMP_1DSURFACE, 1};
	const uint32_t lone[] = {MMP_ATOM};
	const uint32_t plainAtom[] = {MMP_ATOM, 4, 0, 7};
	Check(FromSelectionNames(nothing, 2).IsNone() && FromSelectionNames(noIndex, 2).IsNone() &&
		  FromSelectionNames(unknown, 2).IsNone() && FromSelectionNames(farHandle, 3).IsNone() &&
		  FromSelectionNames(bareSurface, 2).IsNone() && FromSelectionNames(lone, 1).IsNone(),
		  "names that stand for nothing give no id");
	Check(FromSelectionNames(plainAtom, 4) == ScenePickId::Atom(3),
		  "an empty site name is a plain atom; extra names are ignored");
}

int main(int argc, char ** argv) {
	if (argc != 4) {
		std::fprintf(stderr, "usage: %s <preferences> <input> <input with modes>\n", argv[0]);
		return 2;
	}
	if (!InitCorePreferences(argv[1])) return 2;
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(argv[2])) <= 0) return 3;
	if (!data.GetCurrentFramePtr() || data.GetCurrentFramePtr()->GetNumAtoms() < 3) return 3;

	CheckAtomRadii(data);
	CheckPickIds(data);
	CheckSelectionNames();
	CheckFindAtom(data);
	CheckAnnotationTypes(data);
	CheckSurfaceKinds(data);

	MoleculeData vibrating(NULL);
	FileReader modeReader(&vibrating, gPreferences, &progress);
	if (modeReader.ReadFile(std::string(argv[3])) <= 0) return 3;
	CheckVectorStart(vibrating);

	std::printf("%s\n", gFailures == 0 ? "all checks passed" : "FAILED");
	return gFailures == 0 ? 0 : 1;
}
