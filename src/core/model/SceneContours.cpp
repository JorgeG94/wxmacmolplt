#include "SceneContours.h"

#include <algorithm>
#include <cmath>
#include <utility>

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
