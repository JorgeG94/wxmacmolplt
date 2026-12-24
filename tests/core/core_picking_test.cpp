/*
 * Checks CPU picking: the camera's pixel to ray mapping, the ray
 * intersections, hand-made scenes for each pickable thing and the nearest-wins
 * rule, and scenes built from real inputs under default, rotated and zoomed
 * cameras.
 *
 * Usage: core_picking_test <MacMolPlt.Prefs.xml> <input> <input with bonds>
 */

#include "Globals.h"
#include "Camera.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Scene.h"
#include "ScenePicker.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static bool Near(float a, float b, float tolerance = 1e-4f) {return std::fabs(a - b) <= tolerance;}

static Ray MakeRay(float ox, float oy, float oz, float dx, float dy, float dz) {
	Ray ray;
	ray.origin = CPoint3D(ox, oy, oz);
	ray.direction = CPoint3D(dx, dy, dz);
	return ray;
}

// ---------------------------------------------------------------------------

static void TestSphere() {
	const CPoint3D center(0.0f, 0.0f, -5.0f);
	float t = 0.0f;
	Check(ScenePicker::IntersectSphere(MakeRay(0, 0, 0, 0, 0, -1), center, 1.0f, t) && Near(t, 4.0f),
		  "sphere: a ray at the centre hits the near side");
	Check(!ScenePicker::IntersectSphere(MakeRay(0, 2, 0, 0, 0, -1), center, 1.0f, t),
		  "sphere: a ray beside it misses");
	Check(ScenePicker::IntersectSphere(MakeRay(0, 1, 0, 0, 0, -1), center, 1.0f, t) && Near(t, 5.0f),
		  "sphere: a grazing ray hits");
	Check(!ScenePicker::IntersectSphere(MakeRay(0, 0, 0, 0, 0, 1), center, 1.0f, t),
		  "sphere: a sphere behind the origin is missed");
	Check(ScenePicker::IntersectSphere(MakeRay(0, 0, -5, 0, 0, -1), center, 1.0f, t) && Near(t, 1.0f),
		  "sphere: from inside, the ray leaves through the far side");
	Check(!ScenePicker::IntersectSphere(MakeRay(0, 0, 0, 0, 0, -1), center, 0.0f, t),
		  "sphere: a sphere of no radius is not hit");
	Check(ScenePicker::IntersectSphere(MakeRay(0, 0, 0, 0, 0, -2), center, 1.0f, t) && Near(t, 2.0f),
		  "sphere: distance is in units of the ray's direction");
}

static void TestCylinder() {
	const CPoint3D start(-2.0f, 0.0f, -5.0f);
	const CPoint3D end(2.0f, 0.0f, -5.0f);
	float t = 0.0f;
	Check(ScenePicker::IntersectCylinder(MakeRay(0, 0, 0, 0, 0, -1), start, end, 0.5f, kCapsNone, t) &&
		  Near(t, 4.5f), "cylinder: a ray across the side hits its near wall");
	Check(!ScenePicker::IntersectCylinder(MakeRay(0, 1, 0, 0, 0, -1), start, end, 0.5f, kCapsNone, t),
		  "cylinder: a ray above it misses");
	Check(ScenePicker::IntersectCylinder(MakeRay(0, 0.5f, 0, 0, 0, -1), start, end, 0.5f, kCapsNone, t) &&
		  Near(t, 5.0f), "cylinder: a grazing ray hits");
	Check(!ScenePicker::IntersectCylinder(MakeRay(3, 0, 0, 0, 0, -1), start, end, 0.5f, kCapsNone, t),
		  "cylinder: a ray past an open end misses");
	Check(!ScenePicker::IntersectCylinder(MakeRay(0, 0, 0, 0, 0, 1), start, end, 0.5f, kCapsNone, t),
		  "cylinder: a cylinder behind the origin is missed");
	Check(!ScenePicker::IntersectCylinder(MakeRay(-5, 0, -5, 1, 0, 0), start, end, 0.5f, kCapsNone, t),
		  "cylinder: a ray along the axis never meets the side");
	Check(ScenePicker::IntersectCylinder(MakeRay(0, 0, -5, 0, 0, -1), start, end, 0.5f, kCapsNone, t) &&
		  Near(t, 0.5f), "cylinder: from inside, the ray leaves through the wall");
	Check(!ScenePicker::IntersectCylinder(MakeRay(2.4f, 0, 0, 0, 0, -1), start, end, 0.5f, kCapsNone, t),
		  "cylinder: no cap, no hit beyond the end");
	Check(ScenePicker::IntersectCylinder(MakeRay(2.4f, 0, 0, 0, 0, -1), start, end, 0.5f, kCapAtEnd, t) &&
		  t > 4.0f && t < 5.0f, "cylinder: a cap at the end is hit");
	Check(!ScenePicker::IntersectCylinder(MakeRay(2.4f, 0, 0, 0, 0, -1), start, end, 0.5f, kCapAtStart, t),
		  "cylinder: a cap at the other end is not");
	Check(!ScenePicker::IntersectCylinder(MakeRay(0, 0, 0, 0, 0, -1), start, start, 0.5f, kCapsNone, t),
		  "cylinder: zero length has no side");
}

static void TestCameraRays() {
	Camera camera;
	camera.SetViewSize(4.0f / 3.0f, 10.0f, 60.0f);
	Matrix4D rotation;
	InitRotationMatrix(rotation);
	camera.SetView(rotation, CPoint3D(1.0f, 2.0f, 3.0f), 8.0f);
	Viewport viewport;
	viewport.width = 800;
	viewport.height = 600;

	float x, y, depth;
	Check(camera.ProjectToWindow(viewport, CPoint3D(1.0f, 2.0f, 3.0f), x, y, depth) &&
		  Near(x, 400.0f, 0.01f) && Near(y, 300.0f, 0.01f) && Near(depth, 8.0f, 0.001f),
		  "camera: the centroid is in the middle of the window, a window size away");
	Check(camera.ProjectToWindow(viewport, CPoint3D(2.0f, 3.0f, 3.0f), x, y, depth) &&
		  x > 400.0f && y < 300.0f, "camera: +x goes right and +y goes up the window");
	Check(!camera.ProjectToWindow(viewport, CPoint3D(1.0f, 2.0f, 30.0f), x, y, depth),
		  "camera: a point behind the camera does not project");

	Ray ray;
	Check(camera.RayThroughPixel(viewport, 400.0f, 300.0f, ray) &&
		  Near(ray.direction.x, 0.0f) && Near(ray.direction.y, 0.0f) && Near(ray.direction.z, -1.0f) &&
		  Near(ray.origin.x, 1.0f) && Near(ray.origin.y, 2.0f),
		  "camera: the centre pixel looks straight along -z through the centroid");
	// Round trip: the ray through a point's pixel passes through the point.
	const CPoint3D point(1.7f, 1.1f, 2.2f);
	bool round = camera.ProjectToWindow(viewport, point, x, y, depth) &&
				 camera.RayThroughPixel(viewport, x, y, ray);
	if (round) {
		const CPoint3D to = point - ray.origin;
		const float along = to.x * ray.direction.x + to.y * ray.direction.y + to.z * ray.direction.z;
		const CPoint3D closest = ray.origin + ray.direction * along;
		CPoint3D gap = point - closest;
		round = gap.Magnitude() < 1e-3f && along > 0.0f;
	}
	Check(round, "camera: the ray through a point's pixel passes through the point");
	Check(!camera.RayThroughPixel(Viewport(), 1.0f, 1.0f, ray), "camera: an empty viewport makes no ray");

	// The builder's preview canvas: gluPerspective(45, aspect, 0.1, 1000) and an
	// eye 10 from the centroid, picking spheres along the ray through the mouse.
	Camera preview;
	preview.SetPerspective(45.0f, 4.0f / 3.0f, 0.1f, 1000.0f);
	Matrix4D turn;
	InitRotationMatrix(turn);
	preview.SetView(turn, CPoint3D(1.0f, 2.0f, 3.0f), 10.0f);
	Check(preview.RayThroughPixel(viewport, 400.0f, 300.0f, ray), "camera: the preview camera makes a ray");
	float distance = 0.0f;
	Check(ScenePicker::IntersectSphere(ray, CPoint3D(1.0f, 2.0f, 3.0f), 0.5f, distance) &&
		  Near(distance, 9.4f, 0.01f),
		  "camera: the preview's centre pixel hits a sphere at the centroid, 10 from the eye");
	// Half the vertical field of view is 22.5 degrees: a point 10 away and
	// 10 * tan(22.5) above the axis is at the top edge of the window.
	Check(preview.ProjectToWindow(viewport, CPoint3D(1.0f, 2.0f + 10.0f * std::tan(22.5f * 3.14159265f / 180.0f), 3.0f),
								  x, y, depth) && Near(y, 0.0f, 0.05f) && Near(x, 400.0f, 0.05f),
		  "camera: the preview's field of view is the vertical one");
}

// ---------------------------------------------------------------------------
// Hand-made scenes

static SceneAtom MakeAtom(long index, float x, float y, float z, float radius) {
	SceneAtom atom;
	atom.index = index;
	atom.atomType = 6;
	atom.position = CPoint3D(x, y, z);
	atom.sphereRadius = radius;
	atom.drawnRadius = radius;
	return atom;
}

static SceneBond MakeBond(long index, long atom1, long atom2, float radius) {
	SceneBond bond;
	bond.index = index;
	bond.atom1 = atom1;
	bond.atom2 = atom2;
	bond.radius = radius;
	return bond;
}

struct Rig {
	Camera camera;
	Viewport viewport;
	Rig() {
		camera.SetViewSize(4.0f / 3.0f, 10.0f, 60.0f);
		Matrix4D rotation;
		InitRotationMatrix(rotation);
		camera.SetView(rotation, CPoint3D(0.0f, 0.0f, 0.0f), 10.0f);
		viewport.width = 800;
		viewport.height = 600;
	}
	ScenePickId PickAt(const Scene & scene, const CPoint3D & point, float dx = 0.0f, float dy = 0.0f) const {
		float x, y, depth;
		if (!camera.ProjectToWindow(viewport, point, x, y, depth)) return ScenePickId();
		return ScenePicker::Pick(scene, camera, viewport, x + dx, y + dy).id;
	}
};

static void TestHandMadeScenes() {
	Rig rig;
	Scene scene;
	scene.atoms.push_back(MakeAtom(0, -2.0f, 0.0f, 0.0f, 0.6f));
	scene.atoms.push_back(MakeAtom(5, 2.0f, 0.0f, 0.0f, 0.6f));
	scene.bonds.push_back(MakeBond(3, 0, 5, 0.2f));

	Check(rig.PickAt(scene, CPoint3D(-2, 0, 0)) == ScenePickId::Atom(0), "scene: an atom is picked at its centre");
	Check(rig.PickAt(scene, CPoint3D(2, 0, 0)) == ScenePickId::Atom(5),
		  "scene: the atom's model index is returned, not its place in the scene");
	Check(rig.PickAt(scene, CPoint3D(0, 0, 0)) == ScenePickId::Bond(3), "scene: a bond is picked between the atoms");
	Check(rig.PickAt(scene, CPoint3D(0, 3, 0)).IsNone(), "scene: empty space picks nothing");
	Check(ScenePicker::Pick(scene, rig.camera, rig.viewport, 5.0f, 5.0f).distance == 0.0f,
		  "scene: no hit has no distance");

	// Behind the screen position of a nearer atom: the nearer one wins, in
	// either order of the records.
	Scene stacked;
	stacked.atoms.push_back(MakeAtom(0, 0.0f, 0.0f, -2.0f, 1.0f));
	stacked.atoms.push_back(MakeAtom(1, 0.0f, 0.0f, 2.0f, 1.0f));
	Check(rig.PickAt(stacked, CPoint3D(0, 0, 0)) == ScenePickId::Atom(1), "scene: the atom in front wins over the one behind");
	std::swap(stacked.atoms[0], stacked.atoms[1]);
	Check(rig.PickAt(stacked, CPoint3D(0, 0, 0)) == ScenePickId::Atom(1), "scene: ...whatever the record order");
	const ScenePicker::Result front = ScenePicker::Pick(stacked, rig.camera, rig.viewport, 400.0f, 300.0f);
	Check(Near(front.distance, 10.0f - 3.0f - 0.1f + 0.1f, 0.2f), "scene: the distance runs from the near plane to the surface");

	// A bond in front of an atom wins; an atom in front of a bond wins.
	Scene mixed;
	mixed.atoms.push_back(MakeAtom(0, 0.0f, 0.0f, -1.0f, 0.5f));
	mixed.atoms.push_back(MakeAtom(1, -1.0f, 0.0f, 1.0f, 0.2f));
	mixed.atoms.push_back(MakeAtom(2, 1.0f, 0.0f, 1.0f, 0.2f));
	mixed.bonds.push_back(MakeBond(0, 1, 2, 0.2f));
	Check(rig.PickAt(mixed, CPoint3D(0, 0, 1)) == ScenePickId::Bond(0), "scene: a bond in front of an atom wins");
	mixed.atoms[0].position.z = 3.0f;
	Check(rig.PickAt(mixed, CPoint3D(0, 0, 3)) == ScenePickId::Atom(0), "scene: an atom in front of a bond wins");

	// Atoms that are not drawn or not pickable do not take the click.
	Scene hidden = scene;
	hidden.atoms[0].sphereDrawn = false;
	Check(rig.PickAt(hidden, CPoint3D(-2, 0, 0)).kind != ScenePickId::Kind::Atom,
		  "scene: an atom that is not drawn is not picked");
	hidden = scene;
	hidden.atoms[0].ghost = true;
	Check(rig.PickAt(hidden, CPoint3D(-2, 0, 0)).kind != ScenePickId::Kind::Atom,
		  "scene: a ghost atom is not picked");
	hidden = scene;
	hidden.bonds[0].pickable = false;
	Check(rig.PickAt(hidden, CPoint3D(0, 0, 0)).IsNone(), "scene: a bond between ghosts is not picked");
	hidden = scene;
	hidden.bonds[0].visible = false;
	Check(rig.PickAt(hidden, CPoint3D(0, 0, 0)).IsNone(), "scene: a hidden bond is not picked");
	hidden = scene;
	hidden.bonds[0].atom2 = 99;
	Check(rig.PickAt(hidden, CPoint3D(0, 0, 0)).IsNone(), "scene: a bond whose atom is not in the scene is not picked");

	// Wireframe: no spheres, so the cap spheres of the bond answer for the atom.
	Scene wire = scene;
	for (SceneAtom & atom : wire.atoms) {
		atom.sphereDrawn = false;
		atom.drawnRadius = 0.1f;
	}
	wire.atomStyle = SceneAtomStyle::Wireframe;
	wire.bonds[0].capAtom1 = true;
	wire.bonds[0].capAtom2 = true;
	Check(rig.PickAt(wire, CPoint3D(-2, 0, 0)) == ScenePickId::Bond(3), "scene: wireframe picks the bond at an atom");
	Check(rig.PickAt(wire, CPoint3D(0, 0, 0)) == ScenePickId::Bond(3), "scene: wireframe picks the bond between atoms");

	// Multiple bonds: every pipe picks the bond, the gap and the outside do not.
	Scene triple;
	triple.colorBondHalves = true;
	triple.atoms.push_back(MakeAtom(0, -2.0f, 0.0f, 0.0f, 0.3f));
	triple.atoms.push_back(MakeAtom(1, 2.0f, 0.0f, 0.0f, 0.3f));
	SceneBond bond = MakeBond(0, 0, 1, 0.3f);
	bond.order = BondOrder::kTripleBond;
	triple.bonds.push_back(bond);
	// Pipe radius 0.15 / 3 * 1.5 = 0.075; pipes 0.075 * 3.5 = 0.2625 apart, centred.
	Check(rig.PickAt(triple, CPoint3D(0, 0, 0)) == ScenePickId::Bond(0), "scene: the middle pipe of a triple bond picks");
	Check(rig.PickAt(triple, CPoint3D(0, 0.2625f, 0)) == ScenePickId::Bond(0), "scene: the upper pipe of a triple bond picks");
	Check(rig.PickAt(triple, CPoint3D(0, -0.2625f, 0)) == ScenePickId::Bond(0), "scene: the lower pipe of a triple bond picks");
	Check(rig.PickAt(triple, CPoint3D(0, 0.13f, 0)).IsNone(), "scene: the gap between pipes does not");
	Check(rig.PickAt(triple, CPoint3D(0, 0.4f, 0)).IsNone(), "scene: neither does the space outside the pipes");

	// Hydrogen bond: a chain of spheres, with gaps between them.
	Scene hbond;
	hbond.atoms.push_back(MakeAtom(0, -2.0f, 0.0f, 0.0f, 0.2f));
	hbond.atoms.push_back(MakeAtom(1, 2.0f, 0.0f, 0.0f, 0.2f));
	SceneBond chain = MakeBond(0, 0, 1, 0.4f);
	chain.order = BondOrder::kHydrogenBond;
	hbond.bonds.push_back(chain);
	// Spheres of radius 0.2, the first at 0.15 from atom 0, then every 0.5.
	Check(rig.PickAt(hbond, CPoint3D(-2 + 0.15f, 0, 0)) == ScenePickId::Bond(0), "scene: a sphere of a hydrogen bond picks");
	Check(rig.PickAt(hbond, CPoint3D(-2 + 0.15f + 0.5f, 0.0f, 0.0f)) == ScenePickId::Bond(0), "scene: the next sphere picks");
	Check(rig.PickAt(hbond, CPoint3D(-2 + 0.15f + 0.25f, 0.19f, 0.0f)).IsNone(), "scene: the gap between two spheres does not");

	// Annotations.
	Scene notes;
	SceneAnnotation length;
	length.index = 7;
	length.type = SceneAnnotationType::Length;
	length.points = {CPoint3D(-2, 1, 0), CPoint3D(2, 1, 0)};
	length.bondWidth = 0.4f;
	notes.annotations.push_back(length);
	Check(rig.PickAt(notes, CPoint3D(0, 1, 0)) == ScenePickId::Annotation(7), "scene: a length annotation is picked on its line");
	Check(rig.PickAt(notes, CPoint3D(0, 1.3f, 0)).IsNone(), "scene: ...and not beside it");

	SceneAnnotation angle;
	angle.index = 2;
	angle.type = SceneAnnotationType::Angle;
	angle.points = {CPoint3D(2, 0, 0), CPoint3D(0, 0, 0), CPoint3D(0, 2, 0)};
	angle.lineWidth = 0.4f;
	Scene angles;
	angles.annotations.push_back(angle);
	Check(rig.PickAt(angles, CPoint3D(1, 0, 0)) == ScenePickId::Annotation(2), "scene: an angle annotation is picked on a side");
	const float arc = 2.0f * std::cos(0.7853982f);
	Check(rig.PickAt(angles, CPoint3D(arc, arc, 0)) == ScenePickId::Annotation(2), "scene: ...and on its arc");
	Check(rig.PickAt(angles, CPoint3D(0.7f, 0.7f, 0)).IsNone(), "scene: ...but not inside it");

	SceneAnnotation marker;
	marker.index = 4;
	marker.type = SceneAnnotationType::Marker;
	marker.points = {CPoint3D(0, 0, 0)};
	marker.markerRadius = 0.5f;
	Scene markers;
	markers.annotations.push_back(marker);
	Check(rig.PickAt(markers, CPoint3D(0.58f, 0, 0)) == ScenePickId::Annotation(4), "scene: a marker is picked on its ring");
	Check(rig.PickAt(markers, CPoint3D(0, 0, 0)).IsNone(), "scene: ...not in its middle");
	Check(rig.PickAt(markers, CPoint3D(0.8f, 0, 0)).IsNone(), "scene: ...nor outside it");

	SceneAnnotation dihedral;
	dihedral.index = 9;
	dihedral.type = SceneAnnotationType::Dihedral;
	dihedral.points = {CPoint3D(-1, 1, 0), CPoint3D(-1, 0, 0), CPoint3D(1, 0, 0), CPoint3D(1, 0, 1)};
	dihedral.lineWidth = 0.1f;
	Scene dihedrals;
	dihedrals.annotations.push_back(dihedral);
	Check(rig.PickAt(dihedrals, CPoint3D(0.5f, 0.5f, 0.0f)) == ScenePickId::Annotation(9),
		  "scene: the half disc of a dihedral is picked");
	Check(rig.PickAt(dihedrals, CPoint3D(0.5f, -0.5f, 0.0f)).IsNone(),
		  "scene: ...on its side of the line only");

	// 1D surface handles.
	Scene lines;
	SceneSurface1D profile;
	profile.index = 1;
	profile.visible = true;
	profile.origin = CPoint3D(-2, 0, 0);
	profile.end = CPoint3D(2, 0, 0);
	profile.profile.endpointRadius = 0.3f;
	profile.profile.segments.push_back(SceneProfileSegment());
	lines.surfaces.push_back(profile);
	Check(rig.PickAt(lines, CPoint3D(-2, 0, 0)) == ScenePickId::Surface(1, 0), "scene: the first handle of a 1D surface is picked");
	Check(rig.PickAt(lines, CPoint3D(2, 0, 0)) == ScenePickId::Surface(1, 1), "scene: the second handle is picked");
	Check(rig.PickAt(lines, CPoint3D(0, 0, 0)).IsNone(), "scene: the line between them is not");
	std::get<SceneSurface1D>(lines.surfaces[0]).visible = false;
	Check(rig.PickAt(lines, CPoint3D(-2, 0, 0)).IsNone(), "scene: a hidden surface has no handles");
	std::get<SceneSurface1D>(lines.surfaces[0]).visible = true;
	std::get<SceneSurface1D>(lines.surfaces[0]).profile.segments.clear();
	Check(rig.PickAt(lines, CPoint3D(-2, 0, 0)).IsNone(), "scene: an empty plot has no handles");

	// Bond sites: a rod from the atom's centre with a ball on its far end.
	Scene sites;
	sites.atoms.push_back(MakeAtom(4, 0.0f, 0.0f, 0.0f, 0.5f));
	SceneBondSite site;
	site.atomIndex = 4;
	site.site = 2;
	site.position = CPoint3D(0, 0, 0);
	site.direction = CPoint3D(1, 0, 0);
	site.length = 1.5f;
	site.radius = 0.1f;
	sites.bondSites.push_back(site);
	Check(rig.PickAt(sites, CPoint3D(1.0f, 0, 0)) == ScenePickId::BondSite(4, 2),
		  "scene: a bond site is picked on its rod outside the atom");
	Check(rig.PickAt(sites, CPoint3D(1.55f, 0, 0)) == ScenePickId::BondSite(4, 2),
		  "scene: ...and on the ball at its end, beyond the rod");
	Check(rig.PickAt(sites, CPoint3D(1.7f, 0, 0)).IsNone(), "scene: ...but not past the ball");
	Check(rig.PickAt(sites, CPoint3D(1.0f, 0.3f, 0)).IsNone(), "scene: ...nor beside the rod");
	Check(rig.PickAt(sites, CPoint3D(0, 0, 0)) == ScenePickId::Atom(4),
		  "scene: the atom in front of a site's start wins at its centre");
	sites.bondSites[0].direction = CPoint3D(0, 0, 1);
	Check(rig.PickAt(sites, CPoint3D(0, 0, 1.6f)) == ScenePickId::BondSite(4, 2),
		  "scene: a site pointing at the viewer covers the atom's centre with its ball");
	sites.bondSites[0].direction = CPoint3D(1, 0, 0);
	SceneBondSite second = sites.bondSites[0];
	second.site = 3;
	second.direction = CPoint3D(-1, 0, 0);
	sites.bondSites.push_back(second);
	Check(rig.PickAt(sites, CPoint3D(-1.0f, 0, 0)) == ScenePickId::BondSite(4, 3),
		  "scene: each site of an atom is told apart");
	sites.bondSites[1].radius = 0.0f;
	Check(rig.PickAt(sites, CPoint3D(-1.0f, 0, 0)).IsNone(), "scene: a site of no radius is not picked");

	// Ties: the same distance goes to the atom, whatever else is there.
	Scene tie;
	tie.atoms.push_back(MakeAtom(0, 0.0f, 0.0f, 0.0f, 1.0f));
	SceneAtom twin = MakeAtom(1, 0.0f, 0.0f, 0.0f, 1.0f);
	tie.atoms.push_back(twin);
	Check(rig.PickAt(tie, CPoint3D(0, 0, 0)) == ScenePickId::Atom(0), "scene: an exact tie goes to the earlier record");
}

// ---------------------------------------------------------------------------
// Real inputs

/// The middle of the atoms, which the canvas would centre the view on.
static CPoint3D Middle(const Scene & scene) {
	CPoint3D sum;
	for (const SceneAtom & atom : scene.atoms) sum += atom.position;
	return scene.atoms.empty() ? sum : sum * (1.0f / static_cast<float>(scene.atoms.size()));
}

/// Far enough away to see all the atoms, like the canvas's default zoom.
static float DefaultWindowSize(const Scene & scene) {
	const CPoint3D middle = Middle(scene);
	float reach = 1.0f;
	for (const SceneAtom & atom : scene.atoms) {
		CPoint3D offset = atom.position - middle;
		reach = std::fmax(reach, offset.Magnitude());
	}
	return 2.5f * (reach + 1.0f);
}

static Camera MakeCamera(const Scene & scene, float aspect, const Matrix4D rotation, float windowSize) {
	Camera camera;
	camera.SetViewSize(aspect, windowSize, gPreferences->GetGLFOV());
	camera.SetView(rotation, Middle(scene), windowSize);
	return camera;
}

static void TestInput(const char * label, const char * path, bool needBonds, bool needMiddles) {
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(path)) <= 0) {
		Check(false, std::string("read ") + path);
		return;
	}
	Scene scene = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	const std::string name(label);
	Check(!scene.atoms.empty() && (!needBonds || !scene.bonds.empty()), name + ": scene has atoms and bonds");

	Viewport viewport;
	viewport.width = 640;
	viewport.height = 480;
	const float aspect = 640.0f / 480.0f;

	Matrix4D rotated;
	InitRotationMatrix(rotated);
	const float c = std::cos(0.5f), s = std::sin(0.5f);
	rotated[0][0] = c;
	rotated[0][2] = -s;
	rotated[2][0] = s;
	rotated[2][2] = c;
	Matrix4D plain;
	InitRotationMatrix(plain);

	const float base = DefaultWindowSize(scene);
	struct View {
		const char * name;
		const Matrix4D * rotation;
		float windowSize;
	};
	const View views[] = {
		{"default", &plain, base},
		{"rotated", &rotated, base},
		{"zoomed in", &plain, base * 0.5f},
		{"close", &plain, base * 0.25f},
		{"zoomed out, rotated", &rotated, base * 2.0f},
	};
	for (const View & view : views) {
		const Camera camera = MakeCamera(scene, aspect, *view.rotation, view.windowSize);
		int atomsOk = 0, atomsTried = 0;
		for (const SceneAtom & atom : scene.atoms) {
			float x, y, depth;
			if (!atom.IsPickable() || !camera.ProjectToWindow(viewport, atom.position, x, y, depth)) continue;
			if (x < 0 || y < 0 || x >= viewport.width || y >= viewport.height) continue;
			// Skip atoms something nearer is drawn over: another atom's
			// sphere or a bond not attached to it.
			const float pixelsPerUnit = 0.5f * viewport.width / std::tan(gPreferences->GetGLFOV() * 3.14159265f / 180.0f);
			bool covered = false;
			for (const SceneAtom & other : scene.atoms) {
				float ox, oy, od;
				if (&other == &atom || !other.IsPickable() ||
					!camera.ProjectToWindow(viewport, other.position, ox, oy, od)) continue;
				if (od < depth && std::hypot(ox - x, oy - y) < other.drawnRadius * pixelsPerUnit / od + 2.0f)
					covered = true;
			}
			for (const SceneBond & bond : scene.bonds) {
				if (bond.atom1 == atom.index || bond.atom2 == atom.index) continue;
				const SceneAtom * b1 = scene.FindAtom(bond.atom1);
				const SceneAtom * b2 = scene.FindAtom(bond.atom2);
				float x1, y1, d1, x2, y2, d2;
				if (!b1 || !b2 || !camera.ProjectToWindow(viewport, b1->position, x1, y1, d1) ||
					!camera.ProjectToWindow(viewport, b2->position, x2, y2, d2)) continue;
				const float length2 = (x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1);
				float u = length2 > 0 ? ((x - x1) * (x2 - x1) + (y - y1) * (y2 - y1)) / length2 : 0.0f;
				u = std::fmax(0.0f, std::fmin(1.0f, u));
				if (std::hypot(x - (x1 + u * (x2 - x1)), y - (y1 + u * (y2 - y1))) < 8.0f &&
					d1 + u * (d2 - d1) < depth) covered = true;
			}
			if (covered) continue;
			atomsTried++;
			if (ScenePicker::Pick(scene, camera, viewport, x, y).id == atom.PickId()) atomsOk++;
		}
		Check(atomsTried > 0 && atomsOk == atomsTried,
			  name + " (" + view.name + "): every uncovered atom is picked at its centre (" +
			  std::to_string(atomsOk) + "/" + std::to_string(atomsTried) + ")");

		int bondsOk = 0, bondsTried = 0;
		for (const SceneBond & bond : scene.bonds) {
			const SceneAtom * a1 = scene.FindAtom(bond.atom1);
			const SceneAtom * a2 = scene.FindAtom(bond.atom2);
			if (!a1 || !a2 || bond.order == BondOrder::kHydrogenBond) continue;
			const CPoint3D point = a1->position + (a2->position - a1->position) * bond.splitFraction;
			float x, y, depth;
			if (!camera.ProjectToWindow(viewport, point, x, y, depth)) continue;
			// Only where nothing but this bond is on that line of sight.
			bool clear = true;
			for (const SceneAtom & atom : scene.atoms) {
				float ax, ay, ad;
				if (!camera.ProjectToWindow(viewport, atom.position, ax, ay, ad)) continue;
				const float radiusPixels = atom.drawnRadius / depth * viewport.height * 1.5f;
				if (std::hypot(ax - x, ay - y) < radiusPixels + 3.0f && ad <= depth) clear = false;
			}
			for (const SceneBond & other : scene.bonds) {
				if (&other == &bond) continue;
				const SceneAtom * b1 = scene.FindAtom(other.atom1);
				const SceneAtom * b2 = scene.FindAtom(other.atom2);
				if (!b1 || !b2) continue;
				float x1, y1, d1, x2, y2, d2;
				if (!camera.ProjectToWindow(viewport, b1->position, x1, y1, d1) ||
					!camera.ProjectToWindow(viewport, b2->position, x2, y2, d2)) continue;
				const float length2 = (x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1);
				float u = length2 > 0 ? ((x - x1) * (x2 - x1) + (y - y1) * (y2 - y1)) / length2 : 0.0f;
				u = std::fmax(0.0f, std::fmin(1.0f, u));
				if (std::hypot(x - (x1 + u * (x2 - x1)), y - (y1 + u * (y2 - y1))) < 8.0f) clear = false;
			}
			if (!clear) continue;
			bondsTried++;
			if (ScenePicker::Pick(scene, camera, viewport, x, y).id == bond.PickId()) bondsOk++;
		}
		Check(bondsTried == bondsOk && (!needMiddles || bondsTried > 0),
			  name + " (" + view.name + "): every uncovered bond is picked at its middle (" +
			  std::to_string(bondsOk) + "/" + std::to_string(bondsTried) + ")");

		Check(ScenePicker::Pick(scene, camera, viewport, 1.0f, 1.0f).IsHit() == false,
			  name + " (" + view.name + "): the window's corner picks nothing");
	}

	// Wireframe: atoms are not pickable, bonds are.
	gPreferences->DrawWireFrame(true);
	Scene wire = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	gPreferences->DrawWireFrame(false);
	const Camera camera = MakeCamera(scene, aspect, plain, base);
	bool noAtoms = true;
	int bondHits = 0;
	for (const SceneAtom & atom : wire.atoms) {
		float x, y, depth;
		if (!camera.ProjectToWindow(viewport, atom.position, x, y, depth)) continue;
		const ScenePickId id = ScenePicker::Pick(wire, camera, viewport, x, y).id;
		if (id.kind == ScenePickId::Kind::Atom) noAtoms = false;
		if (id.kind == ScenePickId::Kind::Bond) bondHits++;
	}
	Check(noAtoms, name + " (wireframe): no click picks an atom");
	Check(!needBonds || bondHits > 0, name + " (wireframe): bonds are picked at the atoms");
}

int main(int argc, char ** argv) {
	if (argc != 4) {
		std::fprintf(stderr, "usage: %s <preferences> <input> <input with bonds>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;

	TestSphere();
	TestCylinder();
	TestCameraRays();
	TestHandMadeScenes();
	TestInput("water", argv[2], true, false);
	TestInput("ethanol", argv[3], true, true);

	if (gFailures) {
		std::printf("%d checks failed\n", gFailures);
		return 1;
	}
	return 0;
}
