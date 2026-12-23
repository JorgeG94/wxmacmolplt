/*
 * Checks the identity renderers cache surface meshes on: a scene surface record names
 * its Surface (surfaceId) and the revision of its mesh (meshRevision). The
 * scene is rebuilt on every draw, so both must survive rebuilds unchanged,
 * and the revision must change when the mesh does.
 *
 * Usage: core_surface_identity_test <MacMolPlt.Prefs.xml> <input file>
 */

#include "Globals.h"
#include "FileReader.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Scene.h"
#include "SurfaceTypes.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <memory>
#include <cstring>
#include <new>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

class SceneBuilderTestAccess {
public:
	/// A cubic grid of 1 - r^2, so the contour is a sphere around the origin.
	static void FillSphereGrid(General3DSurface & surface, long points) {
		surface.SetNumXGridPoints(points);
		surface.SetNumYGridPoints(points);
		surface.SetNumZGridPoints(points);
		surface.NumGridPoints = points;
		const float increment = 0.4f;
		surface.SetXGridInc(increment);
		surface.SetYGridInc(increment);
		surface.SetZGridInc(increment);
		CPoint3D origin(-increment * (points - 1) / 2, -increment * (points - 1) / 2,
						-increment * (points - 1) / 2);
		surface.SetOrigin(&origin);
		surface.AllocateGrid(points * points * points);
		long n = 0;
		for (long ix = 0; ix < points; ix++)
			for (long iy = 0; iy < points; iy++)
				for (long iz = 0; iz < points; iz++) {
					const float x = origin.x + ix * increment;
					const float y = origin.y + iy * increment;
					const float z = origin.z + iz * increment;
					surface.Grid[n++] = 1.0f - (x * x + y * y + z * z);
				}
		surface.GridMax = 1.0f;
		surface.GridMin = -3.0f;
	}
	static long VertexCount(const General3DSurface & surface) {return surface.NumVertices;}
};

/// The i-th surface of the scene, which these fixtures all make 3D.
static const SceneSurface3D & Volume(const Scene & scene, size_t i) {
	return std::get<SceneSurface3D>(scene.surfaces.at(i));
}

static SceneSurface3D & Volume(Scene & scene, size_t i) {
	return std::get<SceneSurface3D>(scene.surfaces.at(i));
}

int main(int argc, char ** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: %s <preferences> <input>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) {
		std::fprintf(stderr, "unable to load preferences\n");
		return 2;
	}
	MoleculeData data(NULL);
	Progress progress;
	FileReader reader(&data, gPreferences, &progress);
	if (reader.ReadFile(std::string(argv[2])) <= 0) {
		std::fprintf(stderr, "unable to read %s\n", argv[2]);
		return 3;
	}
	Frame * frame = data.GetCurrentFramePtr();
	if (!frame) return 3;

	General3DSurface * first = frame->AppendSurface(std::make_unique<General3DSurface>(gPreferences));
	first->SetVisibility(true);
	first->SolidSurface(true);
	first->SetContourValue(0.5f);
	SceneBuilderTestAccess::FillSphereGrid(*first, 12);
	first->Contour3DGrid(&progress);
	General3DSurface * second = frame->AppendSurface(std::make_unique<General3DSurface>(gPreferences));
	second->SetVisibility(true);
	Check(SceneBuilderTestAccess::VertexCount(*first) > 0, "the fixture contours to a mesh");

	const Scene a = SceneBuilder::Build(data, *gPreferences);
	const Scene b = SceneBuilder::Build(data, *gPreferences);
	Check(a.surfaces.size() == 2 && b.surfaces.size() == 2, "both surfaces are in the scene");
	if (a.surfaces.size() != 2 || b.surfaces.size() != 2) return 1;

	Check(Volume(a, 0).surfaceId != 0, "surface id is assigned");
	Check(Volume(a, 0).surfaceId == Volume(b, 0).surfaceId,
		  "surface id survives a scene rebuild");
	Check(Volume(a, 0).meshRevision == Volume(b, 0).meshRevision,
		  "mesh revision survives a rebuild of unchanged data");
	Check(Volume(a, 0).surfaceId != Volume(a, 1).surfaceId,
		  "two surfaces have different ids (the legacy ID is 0 for both)");
	Check(Volume(a, 0).vertices.data() != Volume(b, 0).vertices.data() ||
		  Volume(a, 0).vertices.empty(),
		  "the scene copies mesh data, so its addresses are not an identity");

	first->SetContourValue(0.8f);
	first->Contour3DGrid(&progress);
	const Scene c = SceneBuilder::Build(data, *gPreferences);
	Check(Volume(c, 0).surfaceId == Volume(a, 0).surfaceId,
		  "surface id is unchanged after contouring again");
	Check(Volume(c, 0).meshRevision != Volume(a, 0).meshRevision,
		  "mesh revision changes when the surface is contoured again");
	Check(Volume(c, 1).meshRevision == Volume(a, 1).meshRevision,
		  "another surface's revision is unaffected");

	const unsigned long long beforeFree = Volume(c, 0).meshRevision;
	first->FreeContour();
	const Scene d = SceneBuilder::Build(data, *gPreferences);
	Check(Volume(d, 0).meshRevision != beforeFree, "freeing the mesh changes the revision");

	// Reusing the previous scene's mesh: a sentinel written into the previous
	// mesh shows up in the new scene only when the mesh was taken, not rebuilt.
	first->SetContourValue(0.5f);
	first->Contour3DGrid(&progress);
	const SceneDisplayState display;
	Scene previous = SceneBuilder::BuildForDisplay(data, *gPreferences, display);
	Check(!Volume(previous, 0).mesh.vertices.empty(), "the fixture has a resolved mesh");
	const SceneMesh fresh = Volume(previous, 0).mesh;
	Volume(previous, 0).mesh.vertices[0].color.r = 0.123f;
	Scene next = SceneBuilder::BuildForDisplay(data, *gPreferences, display, &previous);
	Check(Volume(next, 0).mesh.vertices[0].color.r == 0.123f,
		  "an unchanged surface takes its mesh from the previous scene");
	next = SceneBuilder::BuildForDisplay(data, *gPreferences, display);
	Check(Volume(next, 0).mesh.contentKey == fresh.contentKey,
		  "without a previous scene the mesh is the same, resolved again");
	first->SetTransparency(40);
	next = SceneBuilder::BuildForDisplay(data, *gPreferences, display, &previous);
	Check(Volume(next, 0).mesh.vertices[0].color.r != 0.123f &&
		  Volume(next, 0).mesh.blended, "a new transparency resolves the mesh again");
	first->SetTransparency(0);
	RGBColor red = {12345, 2000, 3000};
	first->SetPosColor(&red);
	next = SceneBuilder::BuildForDisplay(data, *gPreferences, display, &previous);
	Check(Volume(next, 0).mesh.vertices[0].color.r != 0.123f, "a new colour resolves the mesh again");
	first->SetContourValue(0.8f);
	first->Contour3DGrid(&progress);
	next = SceneBuilder::BuildForDisplay(data, *gPreferences, display, &previous);
	Check(Volume(next, 0).mesh.vertices[0].color.r != 0.123f &&
		  Volume(next, 0).mesh.contentKey != fresh.contentKey,
		  "a new mesh revision resolves the mesh again");
	next = SceneBuilder::BuildForDisplay(data, *gPreferences, display, &next);
	Check(next.surfaces.size() == 2, "a scene can be rebuilt from itself");

	// The colour scale of a new 3D surface is a constructor's job: build one
	// in memory filled with NaN bytes, so a member the constructor leaves
	// alone stays NaN and a reuse check comparing it never matches.
	alignas(General3DSurface) unsigned char storage[sizeof(General3DSurface)];
	std::memset(storage, 0xFF, sizeof(storage));
	General3DSurface * poisoned = new (storage) General3DSurface(gPreferences);
	Check(std::isfinite(poisoned->GetMaxSurfaceValue()) && poisoned->GetMaxSurfaceValue() > 0.0f,
		  "a new 3D surface starts with a finite colour scale maximum");
	poisoned->~General3DSurface();

	std::printf("%d failure(s)\n", gFailures);
	return gFailures ? 1 : 0;
}
