#ifndef MACMOLPLT_SCENESURFACEGEOMETRY_H
#define MACMOLPLT_SCENESURFACEGEOMETRY_H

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
std::vector<SceneLineSet> TraceContourLines(const SceneSurface2D & surface,
											float lineWidth);

/// Resolves the mesh of a 3D surface from its raw vertices, normals, triangle
/// list and values: which lobes are drawn, flat or smooth normals, colour by
/// value, alpha. Indices that point outside the vertices drop their triangle.
/// Smooth (surface-normal) meshes share vertices within a lobe; flat ones get
/// three vertices per triangle. wireLineWidth is the width used when the
/// surface is drawn as wire.
SceneMesh BuildSurfaceMesh(const SceneSurface3D & surface, float wireLineWidth);

/// Resolves the plot of a 1D surface along the line from origin to end: one
/// segment per grid interval (values above contourValue are cut off there,
/// heights are value * gridScale, colour runs from red at gridMinimum to blue
/// at the top of the range), rods at the two ends when the value there is not
/// (near) zero, and the radii. Fewer than two grid points, or a grid holding
/// fewer values than it claims, give an empty profile.
SceneProfile BuildSurfaceProfile(const SceneSurface1D & surface);

/// The direction in which a 1D plot's positive values stand off the line from
/// origin to end, given the unit normal of the view plane (the camera's z
/// axis, seen in model space): perpendicular to the line and to the normal, so
/// the plot faces the viewer. Zero when the line points along the normal; the
/// plot then lies flat on the line.
CPoint3D ProfileUpDirection(const CPoint3D & origin, const CPoint3D & end,
							const CPoint3D & viewNormal);

/// True when the mesh BuildSurfaceMesh(current, wireLineWidth) would produce is
/// the one already resolved in previous.mesh: same surface (surfaceId, which
/// must be known), same mesh revision, same sizes of the raw arrays, and equal
/// values of every setting BuildSurfaceMesh reads (lobe counts and colours,
/// solid or wire, transparency, normals, value colouring, target orbital).
/// Comparisons are exact: a NaN setting never matches. previous.mesh must have
/// been built with the same wireLineWidth. Keep in step with BuildSurfaceMesh.
bool CanReuseSurfaceMesh(const SceneSurface3D & previous, const SceneSurface3D & current,
						 float wireLineWidth);

#endif
