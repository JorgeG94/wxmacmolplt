/*
 * Checks the 2D contour lines the scene builder produces (TraceContourLines):
 * where the lines lie, how they are coloured and dashed, and that contour
 * settings which give no valid level spacing produce no contours instead of
 * dividing by zero or looping on a non-finite count.
 *
 * Usage: core_contour_test (needs no input files)
 */

#include "SceneSurfaceGeometry.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// A square grid of f = x - 0.5625 over [0,1] (8 cells of 0.125, so the zero
/// line falls inside a cell), so every contour is a vertical line at
/// x = 0.5625 + level.
static const float kZeroLine = 0.5625f;

static SceneSurface LinearSurface() {
	SceneSurface surface;
	surface.dimensions = 2;
	const long points = 9;
	surface.xGridPoints = points;
	surface.yGridPoints = points;
	surface.xIncrement = CPoint3D(0.125f, 0.0f, 0.0f);
	surface.yIncrement = CPoint3D(0.0f, 0.125f, 0.0f);
	surface.grid.resize(static_cast<size_t>(points * points));
	for (long i = 0; i < points; i++)
		for (long j = 0; j < points; j++)
			surface.grid[static_cast<size_t>(i * points + j)] = 0.125f * i - kZeroLine;
	surface.gridMinimum = -kZeroLine;
	surface.gridMaximum = 1.0f - kZeroLine;
	surface.contourValue = 0.4f;
	surface.contourCount = 3;
	surface.contourBothPosNeg = true;
	surface.showZeroContour = true;
	surface.dashedContours = true;
	surface.positiveColor = SceneColor{1.0f, 0.0f, 0.0f, 1.0f};
	surface.negativeColor = SceneColor{0.0f, 0.0f, 1.0f, 1.0f};
	return surface;
}

static bool AllAtX(const SceneLineSet & set, float x) {
	for (const SceneLineSegment & segment : set.segments) {
		if (std::fabs(segment.start.x - x) > 1e-4f || std::fabs(segment.end.x - x) > 1e-4f)
			return false;
	}
	return !set.segments.empty();
}

static void TestLayout() {
	const SceneSurface surface = LinearSurface();
	const std::vector<SceneLineSet> sets = TraceContourLines(surface, 0.0f);
	Check(sets.size() == 7, "zero contour plus three positive and three negative levels");
	if (sets.size() != 7) return;
	Check(AllAtX(sets[0], kZeroLine) && sets[0].segments.size() == 8,
		  "the zero contour crosses all eight rows at x = 0.5625");
	Check(sets[0].color.r == 0.65f && !sets[0].dashed, "the zero contour is grey, never dashed");
	// Drawing order per level: negative, then positive.
	const float levels[3] = {0.1f, 0.2f, 0.3f};
	for (int k = 0; k < 3; k++) {
		const SceneLineSet & negative = sets[static_cast<size_t>(1 + 2 * k)];
		const SceneLineSet & positive = sets[static_cast<size_t>(2 + 2 * k)];
		Check(AllAtX(negative, kZeroLine - levels[k]) && negative.dashed &&
			  negative.color.b == 1.0f, "negative level " + std::to_string(k + 1));
		Check(AllAtX(positive, kZeroLine + levels[k]) && !positive.dashed &&
			  positive.color.r == 1.0f, "positive level " + std::to_string(k + 1));
	}
	const std::vector<SceneLineSet> thick = TraceContourLines(surface, 0.03f);
	Check(thick.size() == sets.size() && thick.front().width == 0.03f,
		  "the line width is carried on every set");
}

static void TestOptions() {
	SceneSurface surface = LinearSurface();
	surface.contourBothPosNeg = false;
	surface.showZeroContour = false;
	Check(TraceContourLines(surface, 0.0f).size() == 3, "positive levels only");
	surface.gridMaximum = 0.15f;	// the range reaches level 0.1, and one more
	Check(TraceContourLines(surface, 0.0f).size() == 2, "levels beyond the grid maximum are dropped");
}

static void TestInvalidIncrement() {
	const float nan = std::numeric_limits<float>::quiet_NaN();
	const float inf = std::numeric_limits<float>::infinity();
	const float values[] = {0.0f, -0.4f, nan, inf, -inf};
	for (float value : values) {
		SceneSurface surface = LinearSurface();
		surface.contourValue = value;
		surface.showZeroContour = false;
		Check(TraceContourLines(surface, 0.0f).empty(),
			  "contour value " + std::to_string(value) + " gives no contours");
		surface.showZeroContour = true;
		const std::vector<SceneLineSet> sets = TraceContourLines(surface, 0.0f);
		Check(sets.size() == 1 && AllAtX(sets[0], kZeroLine),
			  "contour value " + std::to_string(value) + " keeps only the zero contour");
	}
	SceneSurface surface = LinearSurface();
	surface.contourCount = -1;	// a spacing of contourValue / 0
	surface.showZeroContour = false;
	Check(TraceContourLines(surface, 0.0f).empty(), "negative contour count gives no contours");
	surface = LinearSurface();
	surface.contourCount = 0;
	surface.showZeroContour = false;
	Check(TraceContourLines(surface, 0.0f).empty(), "no contour levels requested gives no contours");
	surface = LinearSurface();
	surface.gridMaximum = 1.0e30f;
	surface.gridMinimum = nan;
	Check(TraceContourLines(surface, 0.0f).size() == 4,
		  "an enormous or undefined grid range is clamped to the requested levels");
}

static void TestBadGrid() {
	SceneSurface surface = LinearSurface();
	surface.grid.pop_back();
	Check(TraceContourLines(surface, 0.0f).empty(), "a grid shorter than it claims gives nothing");
	surface = LinearSurface();
	surface.xGridPoints = 1;
	Check(TraceContourLines(surface, 0.0f).empty(), "a one-point grid gives nothing");
	surface.xGridPoints = -3;
	Check(TraceContourLines(surface, 0.0f).empty(), "a negative point count gives nothing");
}

int main() {
	TestLayout();
	TestOptions();
	TestInvalidIncrement();
	TestBadGrid();
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
