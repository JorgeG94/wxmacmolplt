#ifndef MACMOLPLT_SCENECONTOURS_H
#define MACMOLPLT_SCENECONTOURS_H

#include "Scene.h"

#include <vector>

/// Traces the contour lines of a 2D surface (marching squares over its grid).
/// Levels are contourValue / (contourCount + 1) apart, from zero up to the
/// grid range; negative levels only when contourBothPosNeg is set. The zero
/// contour is grey and only present when showZeroContour is set; dashed
/// contours apply to the negative levels. A contour value that does not give
/// a positive, finite level spacing yields no non-zero contours, and a grid
/// smaller than 2x2 points (or one that holds fewer values than it claims)
/// yields nothing. Returns one set per drawn level, in drawing order.
std::vector<SceneLineSet> TraceContourLines(const SceneSurface & surface,
											float lineWidth);

#endif
