#ifndef MACMOLPLT_SCENE_H
#define MACMOLPLT_SCENE_H

#include "Geometries.h"
#include "MyTypes.h"

#include <cstdint>
#include <string>
#include <vector>

struct SceneColor {
	float r = 0.0f;
	float g = 0.0f;
	float b = 0.0f;
	float a = 1.0f;
};

enum class SceneAtomStyle {
	BallAndStick,
	Wireframe
};

struct SceneAtom {
	long id = -1;
	long atomType = 0;
	CPoint3D position;
	float radius = 0.0f;
	SceneColor color;
	bool visible = true;
	bool selected = false;
	bool symmetryUnique = true;
	bool effectiveFragment = false;
	short patternIndex = 0;
	std::string elementLabel;
};

struct SceneBond {
	long id = -1;
	long atom1 = -1;
	long atom2 = -1;
	BondOrder order = kSingleBond;
	float radius = 0.0f;
	SceneColor color1;
	SceneColor color2;
	bool selected = false;
	bool visible = true;
};

struct SceneVector {
	long id = -1;
	CPoint3D origin;
	CPoint3D direction;
	float width = 0.0f;
	SceneColor color;
	bool gradient = false;
};

struct SceneAnnotation {
	long id = -1;
	int type = 0;
	std::vector<long> atomIds;
	std::vector<CPoint3D> points;
	float value = 0.0f;
	float bondWidth = 0.0f;
	float bondOffset = 0.0f;
	float markerRadius = 0.0f;
};

struct SceneLineSegment {
	CPoint3D start;
	CPoint3D end;
};

/// Segments that share a colour and style: one contour level of a 2D surface.
struct SceneLineSet {
	SceneColor color;
	/// Thickness in scene units; 0 asks for a hairline of the backend's
	/// thinnest line.
	float width = 0.0f;
	/// Each segment is drawn as its first half only.
	bool dashed = false;
	std::vector<SceneLineSegment> segments;
};

struct SceneMeshVertex {
	CPoint3D position;
	CPoint3D normal;
	SceneColor color;
};

/// A triangle mesh with everything resolved for drawing: the lobes to show,
/// normals, colours (by value where requested) and alpha. A renderer uploads
/// the vertices and draws the indices; it makes no choices about them.
struct SceneMesh {
	std::vector<SceneMeshVertex> vertices;
	/// Three per triangle, each below vertices.size().
	std::vector<uint32_t> indices;
	/// Draw as lines instead of filled triangles, unlit, at lineWidth.
	bool wireframe = false;
	float lineWidth = 0.0f;
	/// Alpha below one in the vertices: draw after the opaque geometry,
	/// depth sorted.
	bool blended = false;
	/// Names the vertex and index data; changes whenever they do. Together
	/// with SceneSurface::surfaceId and meshRevision it is a cache key that
	/// survives scene rebuilds.
	uint64_t contentKey = 0;
};

struct SceneSurface {
	long id = -1;
	/// Identity of the underlying Surface object: the same across scene
	/// rebuilds, never reused by another surface. 0 means unknown.
	unsigned long long surfaceId = 0;
	/// Changes whenever the surface's grid or mesh may have changed. Together
	/// with surfaceId it names the mesh data, so renderers can cache on it
	/// instead of on addresses of the vectors below (rebuilt every scene).
	unsigned long long meshRevision = 0;
	short dimensions = 0;
	int surfaceType = 0;
	std::string label;
	bool visible = true;
	bool solid = true;
	bool colorByValue = false;
	bool useSurfaceNormals = false;
	bool contourBothPosNeg = false;
	bool showZeroContour = false;
	bool showPlottingPlane = false;
	bool dashedContours = false;
	bool rgbColoration = false;
	bool invertColoration = false;
	int transparency = 0;
	float contourValue = 0.0f;
	float gridScale = 1.0f;
	float maxValue = 0.0f;
	float gridMinimum = 0.0f;
	float gridMaximum = 0.0f;
	long targetOrb = -1;
	CPoint3D origin;
	CPoint3D end;
	CPoint3D xIncrement;
	CPoint3D yIncrement;
	float zIncrement = 0.0f;
	long xGridPoints = 0;
	long yGridPoints = 0;
	long zGridPoints = 0;
	long contourCount = 0;
	long positiveTriangles = 0;
	long negativeTriangles = 0;
	SceneColor positiveColor;
	SceneColor negativeColor;
	std::vector<float> grid;
	std::vector<float> vertexValues;
	std::vector<CPoint3D> vertices;
	std::vector<CPoint3D> normals;
	std::vector<long> triangles;
	/// 2D surfaces: the contour lines, already traced and coloured. Empty for
	/// other dimensions and when the contour settings give no valid levels.
	std::vector<SceneLineSet> contourLines;
	/// 3D surfaces: the resolved triangle mesh (empty when nothing is drawn).
	SceneMesh mesh;
};

struct SceneSymmetryElement {
	long id = -1;
	CPoint3D origin;
	CPoint3D xAxis;
	CPoint3D yAxis;
	CPoint3D zAxis;
};

struct SceneAxis {
	long id = -1;
	CPoint3D start;
	CPoint3D direction;
	float length = 0.0f;
	float width = 0.0f;
	std::string label;
};

enum class SceneSymmetryPrimitiveType {
	Plane,
	RotationAxis,
	InversionPoint
};

struct SceneSymmetryPrimitive {
	long id = -1;
	SceneSymmetryPrimitiveType type = SceneSymmetryPrimitiveType::Plane;
	CPoint3D origin;
	CPoint3D p1;
	CPoint3D p2;
	int order = 0;
};

enum class SceneOverlaySpace {
	Screen,
	World
};

struct SceneOverlay {
	long id = -1;
	SceneOverlaySpace space = SceneOverlaySpace::Screen;
	std::string text;
	float x = 0.0f;
	float y = 0.0f;
	CPoint3D origin;
	float offset = 0.0f;
	float scale = 0.0f;
	SceneColor color;
};

class Scene {
public:
	SceneAtomStyle atomStyle = SceneAtomStyle::BallAndStick;
	bool symbolLabels = false;
	bool numberLabels = false;
	bool showAtomPatterns = false;
	bool colorBondHalves = false;
	bool showEfpWireframe = false;
	bool showAxes = false;
	bool showSymmetryElements = false;
	std::vector<SceneAtom> atoms;
	std::vector<SceneBond> bonds;
	std::vector<SceneVector> vectors;
	std::vector<SceneAnnotation> annotations;
	std::vector<SceneSurface> surfaces;
	std::vector<SceneAxis> axes;
	std::vector<SceneSymmetryElement> symmetryElements;
	std::vector<SceneSymmetryPrimitive> symmetryPrimitives;
	std::vector<SceneOverlay> overlays;

	std::string Dump(void) const;
};

class MoleculeData;
class WinPrefs;
class Frame;
class DataGroup;
class Surface;
class Surf1DBase;
class Surf2DBase;
class Surf3DBase;

class SceneBuilder {
public:
	static Scene BuildMolecularGeometry(const MoleculeData & data, const WinPrefs & prefs);
	static std::vector<SceneAnnotation> BuildAnnotations(const MoleculeData & data,
														 const WinPrefs & prefs);
	static Scene Build(const MoleculeData & data, const WinPrefs & prefs);
	static Scene Build(const MoleculeData & data, const WinPrefs & prefs,
					   const std::vector<SceneOverlay> & overlays);
	static Scene BuildForDisplay(const MoleculeData & data, const WinPrefs & prefs);

private:
	static Scene BuildInternal(const MoleculeData & data, const WinPrefs & prefs,
							   const std::vector<SceneOverlay> & overlays,
							   bool captureThreeDimensionalGrid);
	static void AddAxes(const MoleculeData & data, Scene & scene);
	static void AddSymmetryPrimitives(const DataGroup & group, float maxSize,
									  Scene & scene);
	static void AddSymmetryElements(const MoleculeData & data, Scene & scene);
	static void AddAtomLabels(const MoleculeData & data, const WinPrefs & prefs,
							  Scene & scene);
	static void AddVibrationVectors(const MoleculeData & data, const WinPrefs & prefs,
									const Frame & frame, Scene & scene);
	static void AddGradientVectors(const WinPrefs & prefs, const Frame & frame,
								   Scene & scene);
	static SceneSurface BuildSurface(const Surface & base, const WinPrefs & prefs,
									 bool captureThreeDimensionalGrid);
	static void FillSurface1D(const Surf1DBase & surface, SceneSurface & built);
	static void FillSurface2D(const Surf2DBase & surface, const WinPrefs & prefs,
							  SceneSurface & built);
	static void FillSurface3D(const Surf3DBase & surface, const Surface & base,
							  const WinPrefs & prefs, bool captureGrid,
							  SceneSurface & built);
};

#endif
