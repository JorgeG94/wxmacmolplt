/*
 * Checks how the surface classes own their arrays: grids and contour arrays
 * are released and replaced as a whole, the contour keeps its data when it
 * outgrows its first allocation, a surface cannot be copied (it has an
 * identity), and the "copy from a pointer" constructors the dialogs use give
 * an independent surface without a grid.
 *
 * Usage: core_surface_storage_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "Prefs.h"
#include "Progress.h"
#include "SurfaceTypes.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <type_traits>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static_assert(!std::is_copy_constructible<Surf1DBase>::value, "surfaces have an identity");
static_assert(!std::is_copy_constructible<Surf2DBase>::value, "surfaces have an identity");
static_assert(!std::is_copy_constructible<Surf3DBase>::value, "surfaces have an identity");
static_assert(!std::is_copy_assignable<Orb3DSurface>::value, "surfaces have an identity");
static_assert(!std::is_copy_constructible<MEP2DSurface>::value, "surfaces have an identity");

class SceneBuilderTestAccess {
public:
	static const std::vector<float> & Grid(const Surf3DBase & s) {return s.Grid;}
	static const std::vector<float> & Values(const Surf3DBase & s) {return s.List;}
	static const std::vector<CPoint3D> & Vertices(const Surf3DBase & s) {return s.ContourHndl;}
	static const std::vector<CPoint3D> & Normals(const Surf3DBase & s) {return s.SurfaceNormals;}
	static const std::vector<long> & Triangles(const Surf3DBase & s) {return s.VertexList;}
	static long Vertex(const Surf3DBase & s) {return s.NumVertices;}
	static long Triangle(const Surf3DBase & s) {return s.NumPosContourTriangles + s.NumNegContourTriangles;}
	static void Fill(Surf3DBase & s, long points, float(*f)(float, float, float)) {
		s.SetNumXGridPoints(points);
		s.SetNumYGridPoints(points);
		s.SetNumZGridPoints(points);
		s.NumGridPoints = points;
		const float increment = 0.25f;
		s.SetXGridInc(increment);
		s.SetYGridInc(increment);
		s.SetZGridInc(increment);
		const float start = -increment * (points - 1) / 2;
		CPoint3D origin(start, start, start);
		s.SetOrigin(&origin);
		s.AllocateGrid(points * points * points);
		long n = 0;
		for (long ix = 0; ix < points; ix++)
			for (long iy = 0; iy < points; iy++)
				for (long iz = 0; iz < points; iz++)
					s.Grid[n++] = f(start + ix * increment, start + iy * increment, start + iz * increment);
	}
};
typedef SceneBuilderTestAccess Access;

/// Many nested sheets, so the contour needs far more vertices than its first allocation.
static float Sheets(float x, float y, float z) {return std::sin(3.0f * x) * std::sin(3.0f * y) * std::sin(3.0f * z);}

static void TestGridReplacement() {
	General3DSurface surface(gPreferences);
	Check(!surface.GridAvailable() && !surface.ContourAvail(), "a new surface has no arrays");
	surface.AllocateGrid(27);
	Check(surface.GridAvailable() && Access::Grid(surface).size() == 27, "AllocateGrid sizes the grid");
	surface.AllocateGrid(64);
	Check(Access::Grid(surface).size() == 64, "allocating again replaces the grid");
	surface.FreeGrid();
	Check(!surface.GridAvailable() && Access::Grid(surface).capacity() == 0, "FreeGrid gives the memory back");
	surface.AllocateGrid(0);
	Check(!surface.GridAvailable(), "no points, no grid");

	Orb2DSurface plane(gPreferences);
	plane.AllocateGrid(16);
	Check(plane.GridAvailable() && plane.ExportPossible(), "2D grid is available");
	const unsigned long long revision = plane.GetMeshRevision();
	plane.FreeGrid();
	Check(!plane.GridAvailable() && plane.GetMeshRevision() != revision, "freeing a 2D grid changes its mesh revision");

	TEDensity1DSurface line(gPreferences);
	line.AllocateGrid(5);
	Check(line.HasGrid(), "1D grid is available");
	line.FreeGrid();
	Check(!line.HasGrid(), "1D grid is freed");
}

static void TestContourGrowth() {
	General3DSurface surface(gPreferences);
	Access::Fill(surface, 20, Sheets);
	Progress progress;
	surface.Contour3DGrid(&progress);
	const long vertices = Access::Vertex(surface);
	const long triangles = Access::Triangle(surface);
	Check(vertices > 2 * 20 * 20 + 12, "the contour outgrew its first allocation");
	Check(Access::Vertices(surface).size() >= (size_t) vertices + 0, "the vertex array holds every vertex");
	Check(Access::Normals(surface).size() == Access::Vertices(surface).size(), "normals are kept as large as the vertices");
	Check(Access::Triangles(surface).size() >= (size_t) (3 * triangles), "the triangle array holds every triangle");

	bool indicesOk = true, normalsOk = true;
	for (long i = 0; i < 3 * triangles; i++) {
		const long v = Access::Triangles(surface)[(size_t) i];
		if (v < 0 || v >= vertices) indicesOk = false;
	}
	for (long i = 0; i < vertices; i++) {
		const CPoint3D & v = Access::Normals(surface)[(size_t) i];
		const float length = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
		if (!(length > 0.99f && length < 1.01f) && length != 0.0f) normalsOk = false;
	}
	Check(indicesOk, "every triangle index names a vertex");
	Check(normalsOk, "every normal is unit length or zero");

	// A second contouring starts from nothing and gives the same mesh.
	const std::vector<CPoint3D> first(Access::Vertices(surface).begin(),
									  Access::Vertices(surface).begin() + vertices);
	surface.Contour3DGrid(&progress);
	bool same = Access::Vertex(surface) == vertices && Access::Triangle(surface) == triangles;
	for (long i = 0; same && i < vertices; i++) {
		const CPoint3D & a = first[(size_t) i];
		const CPoint3D & b = Access::Vertices(surface)[(size_t) i];
		same = a.x == b.x && a.y == b.y && a.z == b.z;
	}
	Check(same, "contouring twice gives the same mesh");

	surface.AllocateList(0);
	Check(Access::Values(surface).size() == Access::Vertices(surface).size(), "the value list follows the contour size");
	surface.FreeContour();
	Check(!surface.ContourAvail() && Access::Triangles(surface).empty() && Access::Normals(surface).empty()
		  && Access::Values(surface).empty(), "FreeContour releases every contour array");
	Check(surface.GridAvailable(), "FreeContour keeps the grid");
	Matrix4D identity = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
	surface.RotateSurface(identity, CPoint3D(0.0f, 0.0f, 0.0f));
	Check(!surface.GridAvailable(), "rotating discards the grid");
}

static void TestPointerCopy() {
	Orb3DSurface original(gPreferences);
	Access::Fill(original, 4, Sheets);
	original.SetTargetOrb(3);
	const std::vector<float> before = Access::Grid(original);
	std::unique_ptr<Orb3DSurface> duplicate(new Orb3DSurface(&original));
	Check(duplicate->GetTargetOrb() == 3, "the pointer copy keeps the settings");
	Check(!duplicate->GridAvailable(), "the pointer copy does not take the grid");
	Access::Fill(*duplicate, 4, [](float, float, float) {return 7.0f;});
	Check(Access::Grid(original) == before, "filling the copy leaves the original grid alone");
	original.FreeGrid();
	Check(Access::Grid(*duplicate).size() == 64 && Access::Grid(*duplicate)[10] == 7.0f,
		  "freeing the original leaves the copy's grid alone");

	Orb2DSurface plane(gPreferences);
	plane.AllocateGrid(9);
	std::unique_ptr<Orb2DSurface> planeCopy(new Orb2DSurface(&plane));
	Check(!planeCopy->GridAvailable() && plane.GridAvailable(), "the 2D pointer copy has no grid");
}

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;
	TestGridReplacement();
	TestContourGrowth();
	TestPointerCopy();
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
