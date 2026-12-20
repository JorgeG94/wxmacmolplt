/*
 * Checks the resolved 3D surface mesh (BuildSurfaceMesh): which lobes are
 * kept, flat and smooth normals, colouring by value, alpha, wire/blended
 * flags, dropped triangles, the content key, mesh reuse, and the 1D plot
 * profile.
 *
 * Usage: core_surface_mesh_test (needs no input files)
 */

#include "SceneSurfaceGeometry.h"

#include <cmath>
#include <cstdio>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static bool Near(float a, float b) {return std::fabs(a - b) < 1e-5f;}

/// Two triangles sharing an edge (the positive lobe) and one more far away
/// (the negative lobe), with surface normals and values.
static SceneSurface Fixture() {
	SceneSurface surface;
	surface.dimensions = 3;
	surface.surfaceType = kOrb3DType;
	surface.targetOrb = 0;
	surface.solid = true;
	surface.useSurfaceNormals = true;
	surface.maxValue = 2.0f;
	surface.positiveColor = SceneColor{1.0f, 0.0f, 0.0f, 1.0f};
	surface.negativeColor = SceneColor{0.0f, 0.0f, 1.0f, 1.0f};
	surface.vertices = {CPoint3D(0, 0, 0), CPoint3D(1, 0, 0), CPoint3D(0, 1, 0),
						CPoint3D(1, 1, 0), CPoint3D(5, 0, 0), CPoint3D(6, 0, 0),
						CPoint3D(5, 1, 0)};
	surface.normals.assign(7, CPoint3D(0.0f, 0.0f, 1.0f));
	surface.triangles = {0, 1, 2, 1, 3, 2, 4, 5, 6};
	surface.positiveTriangles = 2;
	surface.negativeTriangles = 1;
	return surface;
}

static bool IndicesInRange(const SceneMesh & mesh) {
	if (mesh.indices.size() % 3 != 0) return false;
	for (uint32_t index : mesh.indices)
		if (index >= mesh.vertices.size()) return false;
	return true;
}

static void TestLobes() {
	SceneSurface surface = Fixture();
	SceneMesh mesh = BuildSurfaceMesh(surface, 2.0f);
	Check(mesh.indices.size() == 9 && IndicesInRange(mesh), "orbital keeps both lobes");
	Check(mesh.vertices.size() == 7, "smooth normals share vertices within a lobe");
	Check(mesh.vertices[0].color.r == 1.0f && mesh.vertices[6].color.b == 1.0f,
		  "each lobe has its own colour");
	Check(!mesh.wireframe && !mesh.blended && mesh.lineWidth == 2.0f, "solid, opaque");

	surface.surfaceType = kGeneral3DSurface;
	surface.contourBothPosNeg = false;
	mesh = BuildSurfaceMesh(surface, 2.0f);
	Check(mesh.indices.size() == 6, "a general surface without both signs keeps the positive lobe");
	surface.contourBothPosNeg = true;
	Check(BuildSurfaceMesh(surface, 2.0f).indices.size() == 9, "and both with both signs");
	surface.surfaceType = kMEP3D;
	surface.contourBothPosNeg = false;
	Check(BuildSurfaceMesh(surface, 2.0f).indices.size() == 9, "an MEP surface keeps both lobes");
	surface.surfaceType = kOrb3DType;
	surface.targetOrb = -1;
	Check(BuildSurfaceMesh(surface, 2.0f).indices.empty(), "an orbital without a target draws nothing");
}

static void TestNormals() {
	SceneSurface surface = Fixture();
	surface.useSurfaceNormals = false;
	surface.normals.clear();
	const SceneMesh mesh = BuildSurfaceMesh(surface, 1.0f);
	Check(mesh.vertices.size() == 9 && mesh.indices.size() == 9, "flat normals give three vertices per triangle");
	// Counter-clockwise in the xy plane gives +z with the legacy formula.
	Check(Near(mesh.vertices[0].normal.z, 1.0f) && Near(mesh.vertices[0].normal.x, 0.0f),
		  "flat normal of the first triangle");
	surface.vertices[2] = surface.vertices[0];	// degenerate first triangle
	const SceneMesh degenerate = BuildSurfaceMesh(surface, 1.0f);
	bool finite = true;
	for (const SceneMeshVertex & vertex : degenerate.vertices)
		finite = finite && std::isfinite(vertex.normal.x) && std::isfinite(vertex.normal.y) &&
			std::isfinite(vertex.normal.z);
	Check(finite && degenerate.vertices[0].normal.x == 0.0f, "a degenerate triangle gets a zero normal, not NaN");
}

static void TestColoring() {
	SceneSurface surface = Fixture();
	surface.vertexValues = {2.0f, 1.0f, -1.0f, 0.0f, 4.0f, -2.0f, 0.0f};
	SceneMesh mesh = BuildSurfaceMesh(surface, 1.0f);
	Check(Near(mesh.vertices[0].color.r, 1.0f) && Near(mesh.vertices[1].color.r, 0.5f),
		  "positive values scale the positive colour");
	Check(Near(mesh.vertices[2].color.b, 0.5f) && mesh.vertices[2].color.r == 0.0f,
		  "negative values take the negative colour");
	Check(Near(mesh.vertices[4].color.r, 0.0f) && Near(mesh.vertices[4].color.b, 1.0f),
		  "the negative lobe swaps the colours it applies by sign");
	surface.rgbColoration = true;
	mesh = BuildSurfaceMesh(surface, 1.0f);
	Check(Near(mesh.vertices[1].color.r, 0.5f) && Near(mesh.vertices[1].color.g, 0.5f) &&
		  mesh.vertices[1].color.b == 0.0f, "RGB colouring runs green to red");
	surface.invertColoration = true;
	mesh = BuildSurfaceMesh(surface, 1.0f);
	Check(Near(mesh.vertices[1].color.b, 0.5f) && Near(mesh.vertices[1].color.g, 0.5f),
		  "inverted RGB colouring flips the sign");
}

static void TestAlphaAndFlags() {
	SceneSurface surface = Fixture();
	surface.transparency = 25;
	SceneMesh mesh = BuildSurfaceMesh(surface, 1.0f);
	Check(mesh.blended && Near(mesh.vertices[0].color.a, 0.75f), "transparency becomes alpha and the blended flag");
	surface.solid = false;
	mesh = BuildSurfaceMesh(surface, 3.0f);
	Check(mesh.wireframe && !mesh.blended && mesh.vertices[0].color.a == 1.0f &&
		  mesh.lineWidth == 3.0f, "a wire surface is opaque and carries the line width");
}

static void TestBadData() {
	SceneSurface surface = Fixture();
	surface.triangles[4] = 99;
	surface.triangles[0] = -1;
	const SceneMesh mesh = BuildSurfaceMesh(surface, 1.0f);
	Check(mesh.indices.size() == 3 && IndicesInRange(mesh), "triangles with indices outside the vertices are dropped");
	surface = Fixture();
	surface.negativeTriangles = 10;
	Check(BuildSurfaceMesh(surface, 1.0f).indices.size() == 6,
		  "a lobe larger than the triangle list is skipped as a whole, the other still drawn");
	surface = Fixture();
	surface.dimensions = 2;
	Check(BuildSurfaceMesh(surface, 1.0f).indices.empty(), "only 3D surfaces get a mesh");
}

static void TestContentKey() {
	SceneSurface surface = Fixture();
	const SceneMesh first = BuildSurfaceMesh(surface, 1.0f);
	Check(first.contentKey == BuildSurfaceMesh(surface, 1.0f).contentKey, "the key is stable");
	surface.positiveColor.g = 0.5f;
	Check(first.contentKey != BuildSurfaceMesh(surface, 1.0f).contentKey, "a colour change changes the key");
	surface = Fixture();
	surface.transparency = 10;
	Check(first.contentKey != BuildSurfaceMesh(surface, 1.0f).contentKey, "transparency changes the key");
	surface = Fixture();
	surface.vertices[1].x = 1.5f;
	Check(first.contentKey != BuildSurfaceMesh(surface, 1.0f).contentKey, "moving a vertex changes the key");
}

/// CanReuseSurfaceMesh must say no for every setting BuildSurfaceMesh reads:
/// a stale mesh would be drawn otherwise.
static void TestReuse() {
	SceneSurface base = Fixture();
	base.surfaceId = 7;
	base.meshRevision = 3;
	base.mesh = BuildSurfaceMesh(base, 1.0f);
	Check(CanReuseSurfaceMesh(base, base, 1.0f), "an unchanged surface reuses its mesh");
	Check(!CanReuseSurfaceMesh(base, base, 2.0f), "a new wire width does not");
	const auto changed = [&](const std::string & what, void (*edit)(SceneSurface &)) {
		SceneSurface other = base;
		edit(other);
		Check(!CanReuseSurfaceMesh(base, other, 1.0f), what + " does not reuse");
	};
	changed("mesh revision", [](SceneSurface & s) {s.meshRevision++;});
	changed("surface id", [](SceneSurface & s) {s.surfaceId++;});
	changed("dimensions", [](SceneSurface & s) {s.dimensions = 2;});
	changed("surface type", [](SceneSurface & s) {s.surfaceType = kGeneral3DSurface;});
	changed("target orbital", [](SceneSurface & s) {s.targetOrb = 1;});
	changed("solid", [](SceneSurface & s) {s.solid = false;});
	changed("surface normals", [](SceneSurface & s) {s.useSurfaceNormals = false;});
	changed("both signs", [](SceneSurface & s) {s.contourBothPosNeg = true;});
	changed("rgb colouring", [](SceneSurface & s) {s.rgbColoration = true;});
	changed("inverted colouring", [](SceneSurface & s) {s.invertColoration = true;});
	changed("transparency", [](SceneSurface & s) {s.transparency = 20;});
	changed("max value", [](SceneSurface & s) {s.maxValue = 3.0f;});
	changed("positive count", [](SceneSurface & s) {s.positiveTriangles = 1;});
	changed("negative count", [](SceneSurface & s) {s.negativeTriangles = 0;});
	changed("positive colour", [](SceneSurface & s) {s.positiveColor.g = 0.5f;});
	changed("negative colour", [](SceneSurface & s) {s.negativeColor.b = 0.5f;});
	changed("vertex count", [](SceneSurface & s) {s.vertices.pop_back();});
	changed("normal count", [](SceneSurface & s) {s.normals.pop_back();});
	changed("value count", [](SceneSurface & s) {s.vertexValues.assign(7, 1.0f);});
	SceneSurface unknown = base;
	unknown.surfaceId = 0;
	SceneSurface unknownBefore = unknown;
	Check(!CanReuseSurfaceMesh(unknownBefore, unknown, 1.0f), "an unknown surface id never reuses");
	SceneSurface notANumber = base;
	notANumber.maxValue = std::nanf("");
	SceneSurface notANumberBefore = notANumber;
	Check(!CanReuseSurfaceMesh(notANumberBefore, notANumber, 1.0f), "a NaN setting never reuses");
}

static SceneSurface ProfileFixture() {
	SceneSurface surface;
	surface.dimensions = 1;
	surface.origin = CPoint3D(0, 0, 0);
	surface.end = CPoint3D(3, 0, 0);
	surface.xGridPoints = 4;
	surface.grid = {0.0f, 1.0f, 3.0f, 0.5f};
	surface.contourValue = 2.0f;
	surface.gridMinimum = 0.0f;
	surface.gridMaximum = 3.0f;
	surface.gridScale = 2.0f;
	return surface;
}

static void TestProfile() {
	SceneSurface surface = ProfileFixture();
	SceneProfile profile = BuildSurfaceProfile(surface);
	Check(profile.segments.size() == 3, "one segment per grid interval");
	if (profile.segments.size() != 3) return;
	Check(Near(profile.segments[1].baseStart.x, 1.0f) && Near(profile.segments[1].baseEnd.x, 2.0f),
		  "segments step along the line");
	Check(Near(profile.segments[0].heightStart, 0.0f) && Near(profile.segments[0].heightEnd, 2.0f),
		  "heights are value times scale");
	Check(Near(profile.segments[1].heightEnd, 4.0f) && Near(profile.segments[2].heightStart, 4.0f),
		  "values above the contour value are cut off there");
	// Red at the contour value (the top of the range, as the grid maximum is
	// above it), blue at the minimum.
	Check(Near(profile.segments[0].color.r, 0.0f) && Near(profile.segments[0].color.b, 1.0f),
		  "the lowest value is blue");
	Check(Near(profile.segments[2].color.r, 1.0f) && Near(profile.segments[2].color.b, 0.0f),
		  "a value at the contour value is red");
	Check(profile.stubs.size() == 1 && Near(profile.stubs[0].base.x, 3.0f) &&
		  Near(profile.stubs[0].height, 1.0f),
		  "a non-zero value at the end gets a rod, none at a zero start");
	Check(profile.markers.empty(), "and no marker");
	Check(profile.axisRadius > 0.0f && profile.segmentRadius > 0.0f, "radii are resolved");

	surface.grid[0] = 1.5f;
	profile = BuildSurfaceProfile(surface);
	Check(profile.stubs.size() == 2 && profile.markers.size() == 1 &&
		  Near(profile.markers[0].position.x, 3.0f) && Near(profile.stubs[0].height, 3.0f),
		  "a non-zero start adds a rod at the origin and a marker at the last sample");

	surface = ProfileFixture();
	surface.xGridPoints = 1;
	Check(BuildSurfaceProfile(surface).segments.empty(), "one point draws nothing");
	surface = ProfileFixture();
	surface.grid.pop_back();
	Check(BuildSurfaceProfile(surface).segments.empty(), "a short grid draws nothing");
}

static void TestProfileUp() {
	const CPoint3D origin(0, 0, 0);
	const CPoint3D end(3, 0, 0);
	CPoint3D up = ProfileUpDirection(origin, end, CPoint3D(0, 0, 1));
	Check(Near(up.x, 0.0f) && Near(up.y, -1.0f) && Near(up.z, 0.0f),
		  "viewed along z, positive values stand off towards -y");
	up = ProfileUpDirection(origin, end, CPoint3D(0, 1, 0));
	Check(Near(up.z, 1.0f) && Near(up.x, 0.0f), "it turns with the view");
	up = ProfileUpDirection(origin, end, CPoint3D(1, 0, 0));
	Check(Near(up.x, 0.0f) && Near(up.y, 0.0f) && Near(up.z, 0.0f),
		  "a line along the view normal gives no direction");
}

int main() {
	TestLobes();
	TestNormals();
	TestColoring();
	TestAlphaAndFlags();
	TestBadData();
	TestContentKey();
	TestReuse();
	TestProfile();
	TestProfileUp();
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
