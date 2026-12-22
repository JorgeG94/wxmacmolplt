/*
 * Checks GenerateOctahedron, the unit sphere mesh the renderer draws atoms
 * with: vertex and face counts per subdivision level, every index in range,
 * every vertex on the unit sphere, unit normals pointing the way the vertices do,
 * and triangles wound so that their geometric normal points outward.
 *
 * Usage: core_geometries_test
 */

#include "Globals.h"
#include "Geometries.h"

#include <cmath>
#include <cstdio>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static void CheckLevel(int level) {
	const std::string tag = "level " + std::to_string(level) + ": ";
	const OctahedronMesh mesh = GenerateOctahedron(level);
	const int nverts = (2 << (2 * level + 1)) + 2;
	const int nfaces = 2 << (2 * level + 2);
	Check(mesh.NumVertices() == nverts && mesh.NumFaces() == nfaces && mesh.normals.size() == mesh.verts.size(),
		  tag + "vertex, face and normal counts");

	bool inRange = true;
	for (int index : mesh.faces) inRange = inRange && index >= 0 && index < mesh.NumVertices();
	Check(inRange, tag + "every face index names a vertex");

	bool unit = true, normalsMatch = true;
	for (int i = 0; i < mesh.NumVertices(); i++) {
		const float * v = &mesh.verts[3 * i];
		const float * n = &mesh.normals[3 * i];
		unit = unit && std::fabs(std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) - 1.0f) < 1.0e-5f;
		// Averaged face normals: unit length and pointing the way the vertex does, not equal to it
		const float length = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
		normalsMatch = normalsMatch && std::fabs(length - 1.0f) < 1.0e-4f &&
					   (v[0] * n[0] + v[1] * n[1] + v[2] * n[2]) > 0.97f;
	}
	Check(unit, tag + "vertices lie on the unit sphere");
	Check(normalsMatch, tag + "normals are unit and point outward");

	bool outward = true;
	for (int f = 0; f < mesh.NumFaces(); f++) {
		const float * a = &mesh.verts[3 * mesh.faces[3 * f]];
		const float * b = &mesh.verts[3 * mesh.faces[3 * f + 1]];
		const float * c = &mesh.verts[3 * mesh.faces[3 * f + 2]];
		const float e1[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
		const float e2[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
		const float cross[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
								e1[0] * e2[1] - e1[1] * e2[0]};
		const float centre[3] = {a[0] + b[0] + c[0], a[1] + b[1] + c[1], a[2] + b[2] + c[2]};
		outward = outward && (cross[0] * centre[0] + cross[1] * centre[1] + cross[2] * centre[2]) > 0.0f;
	}
	Check(outward, tag + "triangles are wound counter-clockwise seen from outside");
}

int main() {
	for (int level = 0; level <= 4; level++) CheckLevel(level);
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
