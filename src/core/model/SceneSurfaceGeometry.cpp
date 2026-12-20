#include "SceneSurfaceGeometry.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>

#include "Math3D.h"

namespace {

/// How many levels of the given spacing the range reaches (the zero level
/// included), never more than limit. Not-a-number ranges reach none.
long ReachedLevels(float range, float increment, long limit) {
	const float levels = std::fabs(range) / increment;
	if (std::isnan(levels)) return 0;
	if (levels >= static_cast<float>(limit)) return limit;
	return static_cast<long>(levels) + 1;
}

struct CellPoints {
	CPoint3D points[4];
	bool present[4] = {false, false, false, false};
};

/// Where the level crosses the edge of a grid cell: a is the value at the
/// first end, b at the second, offset is the position of the first end and
/// delta the vector to step back from it. Only called when a and b differ in
/// sign, so a - b is never zero.
void Cross(CellPoints & cell, int index, const CPoint3D & offset,
		   const CPoint3D & delta, float a, float b) {
	cell.present[index] = true;
	const float t = a / (a - b);
	cell.points[index] = CPoint3D(offset.x - delta.x * t, offset.y - delta.y * t,
								  offset.z - delta.z * t);
}

void TraceCell(const SceneSurface & surface, long n, long numPoints,
			   const CPoint3D & position, float level, SceneLineSet & out) {
	const float values[4] = {
		surface.grid[static_cast<size_t>(n)] - level,
		surface.grid[static_cast<size_t>(n - 1)] - level,
		surface.grid[static_cast<size_t>(n - numPoints)] - level,
		surface.grid[static_cast<size_t>(n - 1 - numPoints)] - level
	};
	const CPoint3D & xInc = surface.xIncrement;
	const CPoint3D & yInc = surface.yIncrement;
	CellPoints cell;
	if (values[0] * values[1] < 0.0f)
		Cross(cell, 0, position, yInc, values[0], values[1]);
	if (values[0] * values[2] < 0.0f)
		Cross(cell, 1, position, xInc, values[0], values[2]);
	if (values[1] * values[3] < 0.0f)
		Cross(cell, 2, CPoint3D(position.x - yInc.x, position.y - yInc.y,
								position.z - yInc.z),
			  xInc, values[1], values[3]);
	if (values[2] * values[3] < 0.0f)
		Cross(cell, 3, CPoint3D(position.x - xInc.x, position.y - xInc.y,
								position.z - xInc.z),
			  yInc, values[2], values[3]);

	const auto add = [&](int from, int to) {
		out.segments.push_back({cell.points[from], cell.points[to]});
	};
	if (cell.present[0]) {
		if (cell.present[1] || cell.present[2])
			add(0, cell.present[1] ? 1 : 2);
		else if (cell.present[3])
			add(0, 3);
	}
	if (cell.present[1]) {
		if (cell.present[3])
			add(1, 3);
		else if (cell.present[2] && !cell.present[0])
			add(1, 2);
	}
	if (cell.present[2] && cell.present[3]) add(2, 3);
}

SceneLineSet TraceLevel(const SceneSurface & surface, float level,
						const SceneColor & color, bool dashed, float lineWidth) {
	SceneLineSet set;
	set.color = color;
	set.width = lineWidth;
	set.dashed = dashed;
	const long numPoints = surface.xGridPoints;
	long n = numPoints;
	for (long i = 1; i < numPoints; i++) {
		float x = surface.origin.x + i * surface.xIncrement.x;
		float y = surface.origin.y + i * surface.xIncrement.y;
		float z = surface.origin.z + i * surface.xIncrement.z;
		for (long j = 1; j < numPoints; j++) {
			x += surface.yIncrement.x;
			y += surface.yIncrement.y;
			z += surface.yIncrement.z;
			n++;
			TraceCell(surface, n, numPoints, CPoint3D(x, y, z), level, set);
		}
		n++;
	}
	return set;
}

struct Rgb {
	float r = 0.0f, g = 0.0f, b = 0.0f;
};

/// Colour for a vertex value already divided by the surface's maximum.
Rgb ColorForValue(const SceneSurface & surface, float value,
				  const SceneColor & positive, const SceneColor & negative) {
	Rgb out;
	float local = value;
	if (surface.rgbColoration) {
		if (surface.invertColoration) local *= -1.0f;
		if (local < 0.0f) {
			local = std::max(local, -1.0f);
			out.r = 0.0f;
			out.g = local + 1.0f;
			out.b = -local;
		} else {
			local = std::min(local, 1.0f);
			out.r = local;
			out.g = 1.0f - local;
			out.b = 0.0f;
		}
		return out;
	}
	const SceneColor & color = local >= 0.0f ? positive : negative;
	local = std::min(std::fabs(local), 1.0f);
	out.r = color.r * local;
	out.g = color.g * local;
	out.b = color.b * local;
	return out;
}

/// Flat normal of a triangle; zero for a degenerate one, which draws nothing.
CPoint3D FaceNormal(const CPoint3D & a, const CPoint3D & b, const CPoint3D & c) {
	const CPoint3D q = b - a;
	const CPoint3D p = c - a;
	float nx = -(p.y * q.z - p.z * q.y);
	float ny = -(p.z * q.x - p.x * q.z);
	float nz = -(p.x * q.y - p.y * q.x);
	const float lengthSquared = nx * nx + ny * ny + nz * nz;
	if (!(lengthSquared > 0.0f) || std::isinf(lengthSquared)) return CPoint3D(0.0f, 0.0f, 0.0f);
	const float length = 1.0f / std::sqrt(lengthSquared);
	return CPoint3D(nx * length, ny * length, nz * length);
}

/// Builds one lobe (a range of the triangle list) into the mesh.
class LobeBuilder {
public:
	LobeBuilder(const SceneSurface & surface, float alpha, SceneMesh & mesh)
		: surface(surface), alpha(alpha), mesh(mesh),
		  useNormals(surface.useSurfaceNormals &&
					 surface.normals.size() >= surface.vertices.size()),
		  useValues(!surface.vertexValues.empty() &&
					surface.vertexValues.size() >= surface.vertices.size()) {}

	void Add(long firstTriangle, long count, const SceneColor & color,
			 const SceneColor & otherColor) {
		const long available = static_cast<long>(surface.triangles.size() / 3);
		if (count <= 0 || firstTriangle < 0 || firstTriangle + count > available) return;
		std::vector<uint32_t> remap;
		if (useNormals) remap.assign(surface.vertices.size(), kUnset);
		for (long triangle = firstTriangle; triangle < firstTriangle + count; triangle++) {
			long corners[3];
			bool valid = true;
			for (int k = 0; k < 3; k++) {
				corners[k] = surface.triangles[static_cast<size_t>(3 * triangle + k)];
				if (corners[k] < 0 ||
					corners[k] >= static_cast<long>(surface.vertices.size())) valid = false;
			}
			if (!valid) continue;
			CPoint3D face;
			if (!useNormals) {
				face = FaceNormal(surface.vertices[static_cast<size_t>(corners[0])],
								  surface.vertices[static_cast<size_t>(corners[1])],
								  surface.vertices[static_cast<size_t>(corners[2])]);
			}
			for (int k = 0; k < 3; k++) {
				const size_t source = static_cast<size_t>(corners[k]);
				if (useNormals && remap[source] != kUnset) {
					mesh.indices.push_back(remap[source]);
					continue;
				}
				SceneMeshVertex vertex;
				vertex.position = surface.vertices[source];
				vertex.normal = useNormals ? surface.normals[source] : face;
				vertex.color = SceneColor{color.r, color.g, color.b, alpha};
				if (useValues) {
					const Rgb rgb = ColorForValue(surface,
						surface.vertexValues[source] / surface.maxValue, color, otherColor);
					vertex.color = SceneColor{rgb.r, rgb.g, rgb.b, alpha};
				}
				const uint32_t index = static_cast<uint32_t>(mesh.vertices.size());
				mesh.vertices.push_back(vertex);
				if (useNormals) remap[source] = index;
				mesh.indices.push_back(index);
			}
		}
	}

private:
	static constexpr uint32_t kUnset = 0xFFFFFFFFu;
	const SceneSurface & surface;
	float alpha;
	SceneMesh & mesh;
	bool useNormals;
	bool useValues;
};

void HashBytes(uint64_t & hash, const void * data, size_t size) {
	const unsigned char * bytes = static_cast<const unsigned char *>(data);
	for (size_t i = 0; i < size; i++) {
		hash ^= bytes[i];
		hash *= 1099511628211ull;	// FNV-1a
	}
}

uint64_t ContentKey(const SceneMesh & mesh) {
	uint64_t hash = 14695981039346656037ull;
	const unsigned char flags = static_cast<unsigned char>(
		(mesh.wireframe ? 1 : 0) | (mesh.blended ? 2 : 0));
	HashBytes(hash, &flags, sizeof flags);
	HashBytes(hash, &mesh.lineWidth, sizeof mesh.lineWidth);
	for (const SceneMeshVertex & vertex : mesh.vertices) {
		const float values[10] = {vertex.position.x, vertex.position.y, vertex.position.z,
			vertex.normal.x, vertex.normal.y, vertex.normal.z,
			vertex.color.r, vertex.color.g, vertex.color.b, vertex.color.a};
		HashBytes(hash, values, sizeof values);
	}
	if (!mesh.indices.empty())
		HashBytes(hash, mesh.indices.data(), mesh.indices.size() * sizeof(uint32_t));
	return hash;
}

} // namespace

std::vector<SceneLineSet> TraceContourLines(const SceneSurface & surface,
											float lineWidth) {
	std::vector<SceneLineSet> result;
	const long numPoints = surface.xGridPoints;
	if (numPoints < 2 ||
		surface.grid.size() < static_cast<size_t>(numPoints) * static_cast<size_t>(numPoints))
		return result;

	const auto keep = [&](SceneLineSet && set) {
		if (!set.segments.empty()) result.push_back(std::move(set));
	};
	if (surface.showZeroContour) {
		keep(TraceLevel(surface, 0.0f, SceneColor{0.65f, 0.65f, 0.65f, 1.0f},
						false, lineWidth));
	}

	const float increment = surface.contourValue /
		(static_cast<float>(surface.contourCount) + 1.0f);
	if (surface.contourCount < 1 || !std::isfinite(increment) || !(increment > 0.0f))
		return result;
	const long positiveLevels = ReachedLevels(surface.gridMaximum, increment,
											  surface.contourCount + 1);
	const long negativeLevels = ReachedLevels(surface.gridMinimum, increment,
											  surface.contourCount + 1);
	// The level is accumulated, not multiplied, so the lines land exactly
	// where the legacy renderer put them.
	float magnitude = 0.0f;
	for (long contour = 1; contour <= surface.contourCount; contour++) {
		magnitude += increment;
		if (surface.contourBothPosNeg && contour <= negativeLevels) {
			keep(TraceLevel(surface, -magnitude, surface.negativeColor,
							surface.dashedContours, lineWidth));
		}
		if (contour <= positiveLevels) {
			keep(TraceLevel(surface, magnitude, surface.positiveColor, false,
							lineWidth));
		}
	}
	return result;
}

SceneMesh BuildSurfaceMesh(const SceneSurface & surface, float wireLineWidth) {
	SceneMesh mesh;
	mesh.blended = surface.solid && surface.transparency > 0;
	mesh.wireframe = !surface.solid;
	mesh.lineWidth = wireLineWidth;
	if (surface.dimensions != 3 || surface.vertices.empty() || surface.triangles.empty() ||
		surface.vertices.size() >= 0xFFFFFFFFu) return mesh;
	if (surface.surfaceType == kOrb3DType && surface.targetOrb < 0) return mesh;

	const float alpha = mesh.blended ? (100.0f - surface.transparency) / 100.0f : 1.0f;
	LobeBuilder lobes(surface, alpha, mesh);
	lobes.Add(0, surface.positiveTriangles, surface.positiveColor, surface.negativeColor);
	const bool drawNegative = surface.surfaceType == kOrb3DType ||
		surface.surfaceType == kMEP3D ||
		(surface.surfaceType == kGeneral3DSurface && surface.contourBothPosNeg);
	if (drawNegative) {
		lobes.Add(surface.positiveTriangles, surface.negativeTriangles,
				  surface.negativeColor, surface.positiveColor);
	}
	mesh.contentKey = ContentKey(mesh);
	return mesh;
}

namespace {

bool SameColor(const SceneColor & a, const SceneColor & b) {
	return a.r == b.r && a.g == b.g && a.b == b.b && a.a == b.a;
}

} // namespace

bool CanReuseSurfaceMesh(const SceneSurface & previous, const SceneSurface & current,
						 float wireLineWidth) {
	return current.surfaceId != 0 && current.dimensions == 3 &&
		previous.surfaceId == current.surfaceId &&
		previous.meshRevision == current.meshRevision &&
		previous.dimensions == current.dimensions &&
		previous.surfaceType == current.surfaceType &&
		previous.targetOrb == current.targetOrb &&
		previous.solid == current.solid &&
		previous.useSurfaceNormals == current.useSurfaceNormals &&
		previous.contourBothPosNeg == current.contourBothPosNeg &&
		previous.rgbColoration == current.rgbColoration &&
		previous.invertColoration == current.invertColoration &&
		previous.transparency == current.transparency &&
		previous.maxValue == current.maxValue &&
		previous.positiveTriangles == current.positiveTriangles &&
		previous.negativeTriangles == current.negativeTriangles &&
		SameColor(previous.positiveColor, current.positiveColor) &&
		SameColor(previous.negativeColor, current.negativeColor) &&
		previous.vertices.size() == current.vertices.size() &&
		previous.normals.size() == current.normals.size() &&
		previous.triangles.size() == current.triangles.size() &&
		previous.vertexValues.size() == current.vertexValues.size() &&
		previous.mesh.lineWidth == wireLineWidth;
}

SceneProfile BuildSurfaceProfile(const SceneSurface & surface) {
	SceneProfile profile;
	const long points = surface.xGridPoints;
	if (points < 2 || surface.grid.size() < static_cast<size_t>(points)) return profile;
	profile.endpointRadius = 0.05f;
	profile.axisRadius = 0.02f;
	profile.segmentRadius = 0.05f;
	profile.stubRadius = 0.02f;
	profile.markerRadius = 0.05f;

	CPoint3D step = surface.end - surface.origin;
	step *= 1.0f / (points - 1);
	const float rangeFactor = surface.gridMaximum > surface.contourValue
		? 1.0f / (surface.contourValue - surface.gridMinimum)
		: 1.0f / (surface.gridMaximum - surface.gridMinimum);
	CPoint3D currentPoint = surface.origin;
	CPoint3D nextPoint = currentPoint;
	float currentValue = std::min(surface.grid.front(), surface.contourValue);
	for (long i = 0; i < points - 1; i++) {
		const float nextValue = std::min(surface.grid[static_cast<size_t>(i + 1)],
										 surface.contourValue);
		nextPoint = currentPoint + step;
		const float red = (currentValue - surface.gridMinimum) * rangeFactor;
		SceneProfileSegment segment;
		segment.baseStart = currentPoint;
		segment.baseEnd = nextPoint;
		segment.heightStart = currentValue * surface.gridScale;
		segment.heightEnd = nextValue * surface.gridScale;
		segment.color = SceneColor{red, 0.0f, 1.0f - red, 1.0f};
		profile.segments.push_back(segment);
		currentValue = nextValue;
		currentPoint = nextPoint;
	}

	const SceneColor white{1.0f, 1.0f, 1.0f, 1.0f};
	const float first = surface.grid.front();
	const float last = surface.grid[static_cast<size_t>(points - 1)];
	if (std::fabs(first) > 1e-6f) {
		// The sphere sits on the line at the last sample, as it always has,
		// not at the rod it goes with.
		profile.markers.push_back({nextPoint, white});
		profile.stubs.push_back({surface.origin,
			surface.gridScale * std::min(first, surface.contourValue), white});
	}
	if (std::fabs(last) > 1e-6f) {
		profile.stubs.push_back({surface.end,
			surface.gridScale * std::min(last, surface.contourValue), white});
	}
	return profile;
}

CPoint3D ProfileUpDirection(const CPoint3D & origin, const CPoint3D & end,
							const CPoint3D & viewNormal) {
	CPoint3D projectedStart = origin;
	CPoint3D projectedEnd = end;
	ProjectToPlane(viewNormal, origin, projectedStart);
	ProjectToPlane(viewNormal, origin, projectedEnd);
	CPoint3D projectedVector = projectedEnd - projectedStart;
	CPoint3D up;
	CrossProduct3D(&projectedVector, &viewNormal, &up);
	Normalize3D(&up);
	return up;
}
